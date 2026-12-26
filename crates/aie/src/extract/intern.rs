//! Concurrent interning for values discovered while many workers parse at once.
//!
//! Provisional ids depend on which worker arrives first, so they never reach an output. After the
//! scan every table is sorted by content and callers translate ids to ranks, which makes the result
//! independent of thread count and scheduling.

use hashbrown::HashTable;
use rayon::prelude::*;
use rustc_hash::FxHasher;
use std::hash::Hasher;
use std::sync::Mutex;

const SHARD_BITS: u32 = 8;
const SHARDS: usize = 1 << SHARD_BITS;

/// An element of an interned sequence.
pub(crate) trait Item: Copy + Ord + Send + Sync + 'static {
    fn hash_slice(items: &[Self], hasher: &mut FxHasher);
}

impl Item for u8 {
    fn hash_slice(items: &[Self], hasher: &mut FxHasher) {
        hasher.write(items);
    }
}

impl Item for u32 {
    fn hash_slice(items: &[Self], hasher: &mut FxHasher) {
        for pair in items.chunks(2) {
            let high = pair.get(1).copied().unwrap_or(0);
            hasher.write_u64(pair[0] as u64 | (high as u64) << 32);
        }
        hasher.write_usize(items.len());
    }
}

struct Shard<T> {
    table: HashTable<u32>,
    ends: Vec<usize>,
    items: Vec<T>,
}

impl<T: Item> Shard<T> {
    fn get(ends: &[usize], items: &[T], index: u32) -> std::ops::Range<usize> {
        let index = index as usize;
        let start = index.checked_sub(1).map_or(0, |i| ends[i]);
        debug_assert!(ends[index] <= items.len());
        start..ends[index]
    }
}

pub(crate) struct Interner<T> {
    shards: Vec<Mutex<Shard<T>>>,
}

fn hash<T: Item>(items: &[T]) -> u64 {
    let mut hasher = FxHasher::default();
    T::hash_slice(items, &mut hasher);
    hasher.finish()
}

impl<T: Item> Interner<T> {
    pub(crate) fn new() -> Self {
        Self {
            shards: (0..SHARDS)
                .map(|_| {
                    Mutex::new(Shard {
                        table: HashTable::new(),
                        ends: Vec::new(),
                        items: Vec::new(),
                    })
                })
                .collect(),
        }
    }

    /// Provisional id of `value`.
    pub(crate) fn intern(&self, value: &[T]) -> u32 {
        let h = hash(value);
        // hashbrown consumes the top seven bits and the low ones; pick the shard from the middle.
        let shard_index = (h >> 40) as usize % SHARDS;
        let mut shard = self.shards[shard_index].lock().unwrap();
        let Shard { table, ends, items } = &mut *shard;
        let found = table.find(h, |&i| items[Shard::get(ends, items, i)] == *value);
        let local = match found {
            Some(&local) => local,
            None => {
                let local = ends.len() as u32;
                assert!(local < 1 << (32 - SHARD_BITS), "interner shard is full");
                items.extend_from_slice(value);
                ends.push(items.len());
                table.insert_unique(h, local, |&i| hash(&items[Shard::get(ends, items, i)]));
                local
            }
        };
        (local << SHARD_BITS) | shard_index as u32
    }

    /// Sort by content. The second value maps every provisional id to its rank.
    pub(crate) fn into_sorted(self) -> (Sorted<T>, Vec<u32>) {
        let shards: Vec<Shard<T>> = self
            .shards
            .into_iter()
            .map(|s| s.into_inner().unwrap())
            .collect();
        let deepest = shards.iter().map(|s| s.ends.len()).max().unwrap_or(0);
        let mut ids: Vec<u32> = shards
            .iter()
            .enumerate()
            .flat_map(|(s, shard)| {
                (0..shard.ends.len() as u32).map(move |local| (local << SHARD_BITS) | s as u32)
            })
            .collect();
        let value = |id: u32| {
            let shard = &shards[id as usize % SHARDS];
            &shard.items[Shard::get(&shard.ends, &shard.items, id >> SHARD_BITS)]
        };
        ids.par_sort_unstable_by(|&a, &b| value(a).cmp(value(b)));
        let mut rank = vec![u32::MAX; deepest << SHARD_BITS];
        let mut sorted = Sorted {
            ends: Vec::with_capacity(ids.len()),
            items: Vec::with_capacity(shards.iter().map(|s| s.items.len()).sum()),
        };
        for (r, &id) in ids.iter().enumerate() {
            rank[id as usize] = r as u32;
            sorted.items.extend_from_slice(value(id));
            sorted.ends.push(sorted.items.len());
        }
        (sorted, rank)
    }
}

/// Distinct sequences in ascending order.
pub(crate) struct Sorted<T> {
    ends: Vec<usize>,
    items: Vec<T>,
}

impl<T> Sorted<T> {
    pub(crate) fn len(&self) -> usize {
        self.ends.len()
    }

    pub(crate) fn get(&self, index: usize) -> &[T] {
        let start = index.checked_sub(1).map_or(0, |i| self.ends[i]);
        &self.items[start..self.ends[index]]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ranks_depend_on_content_and_not_on_arrival() {
        let values: Vec<Vec<u32>> = (0..5000u32)
            .map(|i| (0..i % 4).map(|j| (i * 7919 + j) % 97).collect())
            .collect();
        let run = |order: &[usize], threads: usize| {
            let interner = Interner::<u32>::new();
            let ids: Vec<(usize, u32)> = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| {
                    order
                        .par_iter()
                        .map(|&i| (i, interner.intern(&values[i])))
                        .collect()
                });
            let (sorted, rank) = interner.into_sorted();
            for r in 1..sorted.len() {
                assert!(sorted.get(r - 1) < sorted.get(r));
            }
            let mut out = vec![0; values.len()];
            for (i, id) in ids {
                out[i] = rank[id as usize];
                assert_eq!(sorted.get(out[i] as usize), values[i]);
            }
            out
        };
        let forward: Vec<usize> = (0..values.len()).collect();
        let backward: Vec<usize> = (0..values.len()).rev().collect();
        assert_eq!(run(&forward, 1), run(&backward, 4));
    }

    #[test]
    fn odd_lengths_and_zero_padding_do_not_collide() {
        let interner = Interner::<u32>::new();
        let ids: Vec<u32> = [&[][..], &[0], &[0, 0], &[0, 0, 0], &[1], &[1, 0]]
            .iter()
            .map(|v| interner.intern(v))
            .collect();
        let distinct: std::collections::BTreeSet<u32> = ids.iter().copied().collect();
        assert_eq!(distinct.len(), ids.len());
        let bytes = Interner::<u8>::new();
        assert_eq!(bytes.intern(b"ACGT"), bytes.intern(b"ACGT"));
        assert_ne!(bytes.intern(b"ACGT"), bytes.intern(b"ACGTA"));
    }
}
