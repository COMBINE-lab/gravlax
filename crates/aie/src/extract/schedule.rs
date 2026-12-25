//! Running jobs in an order that lets their inputs go early.
//!
//! Rayon splits a range in halves, so its threads work on distant parts of it and need every input
//! until the end. A library's evidence is large enough that this would double the memory footprint
//! of each stage; here jobs start in ascending order, and inputs shared by neighbouring jobs are
//! dropped by the last of them.

use anyhow::Result;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::RwLock;

/// Run jobs `0..n` on all threads, starting them in ascending order.
pub(super) fn in_order<T: Send>(
    n: usize,
    job: impl Fn(usize) -> Result<T> + Sync,
) -> Result<Vec<T>> {
    in_order_with(n, |_: &mut (), index| job(index))
}

/// [`in_order`] with buffers that a thread keeps from job to job. New ones for every job would be
/// placed all over the memory that earlier stages have freed, and bring it back into use.
pub(super) fn in_order_with<S: Default, T: Send>(
    n: usize,
    job: impl Fn(&mut S, usize) -> Result<T> + Sync,
) -> Result<Vec<T>> {
    let next = AtomicUsize::new(0);
    let work = || {
        let (mut done, mut scratch) = (Vec::new(), S::default());
        loop {
            let index = next.fetch_add(1, Ordering::Relaxed);
            if index >= n {
                return Ok(done);
            }
            // After a failure nobody starts another job.
            let result = job(&mut scratch, index);
            done.push((
                index,
                result.inspect_err(|_| next.store(n, Ordering::Relaxed))?,
            ));
        }
    };
    let done: Vec<Vec<(usize, T)>> = rayon::broadcast(|_| work())
        .into_iter()
        .collect::<Result<_>>()?;
    let mut done: Vec<(usize, T)> = done.into_iter().flatten().collect();
    done.sort_unstable_by_key(|d| d.0);
    Ok(done.into_iter().map(|d| d.1).collect())
}

/// Values that are each dropped once the announced number of jobs has used them.
pub(super) struct Shelf<T>(Vec<(RwLock<Option<T>>, AtomicUsize)>);

impl<T> Shelf<T> {
    /// Takes every value with its number of uses.
    pub(super) fn new(values: impl IntoIterator<Item = (T, usize)>) -> Self {
        let slot = |(value, uses)| {
            (
                RwLock::new((uses > 0).then_some(value)),
                AtomicUsize::new(uses),
            )
        };
        Self(values.into_iter().map(slot).collect())
    }

    /// Use a value once.
    pub(super) fn with<R>(&self, index: usize, run: impl FnOnce(&T) -> R) -> R {
        let (value, uses) = &self.0[index];
        let out = {
            let value = value.read().expect("no job panicked");
            run(value
                .as_ref()
                .expect("a value has as many uses as announced"))
        };
        if uses.fetch_sub(1, Ordering::AcqRel) == 1 {
            *value.write().expect("no job panicked") = None;
            crate::allocator::release_free_memory();
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use anyhow::bail;
    use std::sync::Arc;

    #[test]
    fn results_keep_their_order_and_failures_stop_the_queue() {
        assert_eq!(
            in_order(1000, |i| Ok(i * i)).unwrap(),
            (0..1000).map(|i| i * i).collect::<Vec<_>>()
        );
        assert!(in_order(0, |_| Ok(())).unwrap().is_empty());
        let started = AtomicUsize::new(0);
        let result = in_order(1_000_000, |i| {
            started.fetch_add(1, Ordering::Relaxed);
            if i == 10 {
                bail!("job {i}");
            }
            Ok(())
        });
        assert_eq!(result.unwrap_err().to_string(), "job 10");
        assert!(started.into_inner() < 1_000_000);
    }

    #[test]
    fn values_live_until_their_last_use() {
        let values: Vec<Arc<usize>> = (0..10).map(Arc::new).collect();
        let shelf = Shelf::new(values.iter().cloned().map(|v| (v, 5)));
        in_order(50, |i| {
            shelf.with(i / 5, |v| assert_eq!(**v, i / 5));
            Ok(())
        })
        .unwrap();
        assert!(values.iter().all(|v| Arc::strong_count(v) == 1));
        // Without a use there is no reason to keep a value at all.
        let unused = Shelf::new([(values[0].clone(), 0)]);
        assert_eq!(Arc::strong_count(&values[0]), 1);
        drop(unused);
    }
}
