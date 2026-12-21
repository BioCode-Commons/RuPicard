//! GCS NIO settings with no client construction or credential discovery.
#![allow(non_snake_case)]
use std::sync::Arc;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CloudStorageConfiguration {
    pub workingDirectory: &'static str,
    pub permitEmptyPathComponents: bool,
    pub stripPrefixSlash: bool,
    pub usePseudoDirectories: bool,
    pub blockSize: i32,
    pub maxChannelReopens: i32,
    pub userProject: Option<Arc<[u16]>>,
    pub useUserProjectOnlyForRequesterPaysBuckets: bool,
    pub retryableHttpCodes: &'static [i32],
    pub reopenableExceptions: &'static [&'static str],
}
impl Default for CloudStorageConfiguration {
    fn default() -> Self {
        Self {
            workingDirectory: "/",
            permitEmptyPathComponents: false,
            stripPrefixSlash: true,
            usePseudoDirectories: true,
            blockSize: 2_097_152,
            maxChannelReopens: 0,
            userProject: None,
            useUserProjectOnlyForRequesterPaysBuckets: false,
            retryableHttpCodes: &[500, 502, 503],
            reopenableExceptions: &[
                "javax.net.ssl.SSLException",
                "java.io.EOFException",
                "java.net.SocketException",
                "java.net.SocketTimeoutException",
            ],
        }
    }
}
/// Both timeouts are in milliseconds.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct HttpTransportOptions {
    pub connectTimeout: i32,
    pub readTimeout: i32,
}
#[derive(Clone, Debug, PartialEq)]
pub struct RetrySettings {
    pub maxAttempts: i32,
    pub maxRetryDelayMillis: i64,
    pub totalTimeoutMillis: i64,
    pub initialRetryDelayMillis: i64,
    pub retryDelayMultiplier: f64,
    pub initialRpcTimeoutMillis: i64,
    pub rpcTimeoutMultiplier: f64,
    pub maxRpcTimeoutMillis: i64,
    pub jittered: bool,
}
/// Only the transport and retry fields are replaced by Picard.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct StorageOptions {
    pub transportOptions: Option<Arc<HttpTransportOptions>>,
    pub retrySettings: Option<Arc<RetrySettings>>,
    pub projectId: Option<Arc<[u16]>>,
}
#[derive(Clone, Debug, Default)]
pub struct StorageOptionsBuilder(pub StorageOptions);
impl StorageOptionsBuilder {
    pub fn setTransportOptions(&mut self, options: HttpTransportOptions) -> &mut Self {
        self.0.transportOptions = Some(Arc::new(options));
        self
    }
    pub fn setRetrySettings(&mut self, retry: RetrySettings) -> &mut Self {
        self.0.retrySettings = Some(Arc::new(retry));
        self
    }
    pub fn build(&self) -> Arc<StorageOptions> {
        Arc::new(self.0.clone())
    }
}
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ProviderSettings {
    pub configuration: Option<Arc<CloudStorageConfiguration>>,
    pub storageOptions: Option<Arc<StorageOptions>>,
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn build_is_an_immutable_snapshot() {
        let mut builder = StorageOptionsBuilder::default();
        let first = builder
            .setTransportOptions(HttpTransportOptions {
                connectTimeout: 1,
                readTimeout: 2,
            })
            .build();
        let second = builder
            .setTransportOptions(HttpTransportOptions {
                connectTimeout: 2,
                readTimeout: 4,
            })
            .build();
        assert_eq!(first.transportOptions.as_ref().unwrap().readTimeout, 2);
        assert_eq!(second.transportOptions.as_ref().unwrap().readTimeout, 4);
    }
}
