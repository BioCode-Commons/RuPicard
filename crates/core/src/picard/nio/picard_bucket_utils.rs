//! Port of `picard/nio/PicardBucketUtils.java` (owner: S0C): the scheme
//! names and the tests on them. Its temporary remote paths have no caller in
//! Picard's main code (they serve Picard's own tests).

use rupicard_boundary::wire::JavaString;

/// `GOOGLE_CLOUD_STORAGE_FILESYSTEM_SCHEME`.
pub const GOOGLE_CLOUD_STORAGE_FILESYSTEM_SCHEME: &str = "gs";
/// `HTTP_FILESYSTEM_PROVIDER_SCHEME`.
pub const HTTP_FILESYSTEM_PROVIDER_SCHEME: &str = "http";
/// `HTTPS_FILESYSTEM_PROVIDER_SCHEME`.
pub const HTTPS_FILESYSTEM_PROVIDER_SCHEME: &str = "https";
/// `HDFS_SCHEME`.
pub const HDFS_SCHEME: &str = "hdfs";
/// `FILE_SCHEME`.
pub const FILE_SCHEME: &str = "file";

/// `isGcsUrl(pathSpec)`, from the path's scheme.
pub fn is_gcs_url(scheme: &JavaString) -> bool {
    scheme.eq_str(GOOGLE_CLOUD_STORAGE_FILESYSTEM_SCHEME)
}

/// `isEligibleForPrefetching(...)`, from the path's scheme (None for null).
pub fn is_eligible_for_prefetching(scheme: Option<&JavaString>) -> bool {
    scheme.is_some_and(|s| {
        s.eq_str(GOOGLE_CLOUD_STORAGE_FILESYSTEM_SCHEME)
            || s.eq_str(HTTP_FILESYSTEM_PROVIDER_SCHEME)
            || s.eq_str(HTTPS_FILESYSTEM_PROVIDER_SCHEME)
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn schemes() {
        let j = JavaString::of;
        assert!(is_gcs_url(&j("gs")));
        assert!(!is_gcs_url(&j("GS")));
        for (s, want) in [
            ("gs", true),
            ("http", true),
            ("https", true),
            ("hdfs", false),
            ("file", false),
            ("", false),
        ] {
            assert_eq!(is_eligible_for_prefetching(Some(&j(s))), want, "{s}");
        }
        assert!(!is_eligible_for_prefetching(None));
    }
}
