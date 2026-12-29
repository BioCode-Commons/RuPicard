/*
 * The MIT License
 *
 * Copyright (c) 2018 The Broad Institute
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
 * THE SOFTWARE.
 */
//! Picard defaults for the local Google Cloud Storage NIO settings provider.
#![allow(non_snake_case)]
use crate::helpers::exceptions;
pub use rupicard_gcs_nio::configuration::{
    CloudStorageConfiguration, HttpTransportOptions, ProviderSettings, RetrySettings,
    StorageOptions, StorageOptionsBuilder,
};
use rupicard_jdk::java::lang::{j_str::JStr, throwable::JResult};
use std::sync::{Arc, LazyLock, Mutex};
static SETTINGS: LazyLock<Mutex<ProviderSettings>> = LazyLock::new(Mutex::default);

/// A later failure must leave the configuration installed by the first setter.
pub trait StorageProvider {
    fn setDefaultCloudStorageConfiguration(
        &mut self,
        configuration: Arc<CloudStorageConfiguration>,
    ) -> JResult<()>;
    fn newBuilder(&mut self) -> JResult<StorageOptionsBuilder> {
        Ok(StorageOptionsBuilder::default())
    }
    fn build(&mut self, builder: &StorageOptionsBuilder) -> JResult<Arc<StorageOptions>> {
        Ok(builder.build())
    }
    fn setStorageOptions(&mut self, options: Arc<StorageOptions>) -> JResult<()>;
}
impl StorageProvider for ProviderSettings {
    fn setDefaultCloudStorageConfiguration(
        &mut self,
        configuration: Arc<CloudStorageConfiguration>,
    ) -> JResult<()> {
        self.configuration = Some(configuration);
        Ok(())
    }
    fn setStorageOptions(&mut self, options: Arc<StorageOptions>) -> JResult<()> {
        self.storageOptions = Some(options);
        Ok(())
    }
}
pub struct GoogleStorageUtils;
impl GoogleStorageUtils {
    pub fn initialize() -> JResult<()> {
        let mut settings = SETTINGS.lock().unwrap_or_else(|e| e.into_inner());
        Self::initialize_with(&mut *settings)
    }
    pub fn initialize_with(provider: &mut impl StorageProvider) -> JResult<()> {
        provider
            .setDefaultCloudStorageConfiguration(Self::getCloudStorageConfiguration(20, None))?;
        let mut builder = provider.newBuilder()?;
        let options = provider.build(Self::setGenerousTimeouts(Some(&mut builder))?)?;
        provider.setStorageOptions(options)
    }
    pub fn settings() -> ProviderSettings {
        SETTINGS.lock().unwrap_or_else(|e| e.into_inner()).clone()
    }
    pub fn getCloudStorageConfiguration(
        maxReopens: i32,
        requesterProject: Option<Arc<[u16]>>,
    ) -> Arc<CloudStorageConfiguration> {
        let project = requesterProject.filter(|s| !s.is_empty());
        Arc::new(CloudStorageConfiguration {
            maxChannelReopens: maxReopens,
            useUserProjectOnlyForRequesterPaysBuckets: project.is_some(),
            userProject: project,
            usePseudoDirectories: true,
            ..CloudStorageConfiguration::default()
        })
    }
    pub fn setGenerousTimeouts(
        builder: Option<&mut StorageOptionsBuilder>,
    ) -> JResult<&mut StorageOptionsBuilder> {
        let builder=builder.ok_or_else(||exceptions::error("java.lang.NullPointerException", JStr::from(concat!(
                "Cannot invoke \"com.google.cloud.storage.StorageOptions$Builder.",
                "setTransportOptions(com.google.cloud.TransportOptions)\" because \"builder\" is null"
            ))))?;
        Ok(builder
            .setTransportOptions(HttpTransportOptions {
                connectTimeout: 120_000,
                readTimeout: 120_000,
            })
            .setRetrySettings(RetrySettings {
                maxAttempts: 15,
                maxRetryDelayMillis: 256_000,
                totalTimeoutMillis: 4_000_000,
                initialRetryDelayMillis: 1_000,
                retryDelayMultiplier: 2.0,
                initialRpcTimeoutMillis: 180_000,
                rpcTimeoutMultiplier: 1.0,
                maxRpcTimeoutMillis: 180_000,
                jittered: true,
            }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rupicard_jdk::java::lang::throwable::JavaException;
    #[test]
    fn project_keeps_raw_units_and_reference() {
        for units in [vec![], vec![32], vec![0, 0xd800], vec![0xdc00, 65]] {
            let input: Arc<[u16]> = units.into();
            let c = GoogleStorageUtils::getCloudStorageConfiguration(i32::MIN, Some(input.clone()));
            assert_eq!(c.maxChannelReopens, i32::MIN);
            assert_eq!(
                c.useUserProjectOnlyForRequesterPaysBuckets,
                !input.is_empty()
            );
            if input.is_empty() {
                assert!(c.userProject.is_none());
            } else {
                assert!(Arc::ptr_eq(c.userProject.as_ref().unwrap(), &input));
            }
        }
    }
    #[test]
    fn settings_change_in_place_but_leave_other_fields_alone() {
        let mut b = StorageOptionsBuilder::default();
        let name: Arc<[u16]> = vec![65, 66].into();
        b.0.projectId = Some(name.clone());
        let original = std::ptr::from_mut(&mut b);
        let out = GoogleStorageUtils::setGenerousTimeouts(Some(&mut b)).unwrap();
        assert_eq!(original, std::ptr::from_mut(out));
        let first = out.build();
        assert!(Arc::ptr_eq(first.projectId.as_ref().unwrap(), &name));
        let second = GoogleStorageUtils::setGenerousTimeouts(Some(out))
            .unwrap()
            .build();
        assert_eq!(first, second);
        assert!(!Arc::ptr_eq(
            first.transportOptions.as_ref().unwrap(),
            second.transportOptions.as_ref().unwrap()
        ));
        assert_eq!(
            second.retrySettings.as_ref().unwrap().totalTimeoutMillis,
            4_000_000
        );
        assert_eq!(
            GoogleStorageUtils::setGenerousTimeouts(None)
                .unwrap_err()
                .class,
            "java.lang.NullPointerException"
        );
    }
    struct Failure(ProviderSettings);
    impl StorageProvider for Failure {
        fn setDefaultCloudStorageConfiguration(
            &mut self,
            c: Arc<CloudStorageConfiguration>,
        ) -> JResult<()> {
            self.0.setDefaultCloudStorageConfiguration(c)
        }
        fn build(&mut self, _: &StorageOptionsBuilder) -> JResult<Arc<StorageOptions>> {
            Err(JavaException {
                class: "java.lang.LinkageError",
                message: None,
            })
        }
        fn setStorageOptions(&mut self, _: Arc<StorageOptions>) -> JResult<()> {
            panic!("build failed")
        }
    }
    #[test]
    fn failed_build_leaves_first_update_in_place() {
        let mut provider = Failure(ProviderSettings::default());
        assert_eq!(
            GoogleStorageUtils::initialize_with(&mut provider)
                .unwrap_err()
                .class,
            "java.lang.LinkageError"
        );
        assert_eq!(provider.0.configuration.unwrap().maxChannelReopens, 20);
        assert!(provider.0.storageOptions.is_none());
    }
}
