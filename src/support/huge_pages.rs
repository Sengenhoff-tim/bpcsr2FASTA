//! Transparent huge pages for the dedup tables. A table is read and written at random
//! over ~1.6 GiB per writer (~100 GiB in all on production): with 4 KiB pages nearly every
//! access misses the TLB, with 2 MiB pages far more of a table is within its reach. Most
//! Linux systems (Ubuntu's default included) set
//! `/sys/kernel/mm/transparent_hugepage/enabled` to `madvise`, so memory gets huge pages
//! only when the process asks for them; with `always` it gets them anyway, with `never`
//! asking does nothing.

/// A boxed slice of `len` values from `fill`, with huge pages asked for before its memory
/// is first written (advice only applies to pages not yet touched).
pub fn huge_page_slice<T>(len: usize, fill: impl FnMut() -> T) -> Box<[T]> {
    let mut values: Vec<T> = Vec::with_capacity(len);
    advise_huge_pages(values.as_ptr().cast(), len * size_of::<T>());
    values.resize_with(len, fill);
    // `with_capacity` allocated exactly `len`, so this keeps the advised allocation
    values.into_boxed_slice()
}

/// Asks for huge pages on the whole 2 MiB pages within `bytes` from `start`. Best effort:
/// a kernel without them declines (logged once), other systems ignore it.
#[cfg(target_os = "linux")]
fn advise_huge_pages(start: *const u8, bytes: usize) {
    use std::{
        ffi::c_void,
        ptr::NonNull,
        sync::atomic::{AtomicBool, Ordering},
    };

    use nix::sys::mman::{MmapAdvise, madvise};

    const HUGE_PAGE: usize = 2 << 20;
    static DECLINED: AtomicBool = AtomicBool::new(false);

    // the allocator need not align a large block to a page, let alone a huge one
    let begin = (start as usize).next_multiple_of(HUGE_PAGE);
    let end = (start as usize + bytes) / HUGE_PAGE * HUGE_PAGE;
    let Some(addr) = NonNull::new(begin as *mut c_void).filter(|_| end > begin) else {
        return;
    };
    // SAFETY: [begin, end) lies within the caller's live allocation, and MADV_HUGEPAGE
    // only changes how its pages are backed, never their contents
    if let Err(e) = unsafe { madvise(addr, end - begin, MmapAdvise::MADV_HUGEPAGE) }
        && !DECLINED.swap(true, Ordering::Relaxed)
    {
        tracing::debug!("SIZING: huge pages declined for the dedup tables ({e}); 4 KiB pages");
    }
}

#[cfg(not(target_os = "linux"))]
fn advise_huge_pages(_start: *const u8, _bytes: usize) {}
