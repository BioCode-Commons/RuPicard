//! Port of picard/vcf/filter/FilterVcf.java (owner T28).
use super::super::vcf_format_converter::{check_compressed_header, open_variant_reader};
use super::{
    allele_balance_filter::AlleleBalanceFilter,
    depth_filter::DepthFilter,
    filter_applying_variant_iterator::{FilterApplyingVariantIterator, FilterCursor, TextCallPlan},
    fisher_strand_filter::FisherStrandFilter,
    genotype_filter::GenotypeFilter,
    genotype_quality_filter::GenotypeQualityFilter,
    qd_filter::QdFilter,
    variant_filter::VariantFilter,
};
use crate::picard::cmdline::command_line_program::{NativeResult, check_files};
use ruhtsjdk::htsjdk::{
    samtools::util::IOUtil,
    variant::{
        variantcontext::{
            VariantContext,
            filter::JavascriptVariantFilter,
            writer::{Options, VariantContextWriterBuilder},
        },
        vcf::{
            VCFCallsReader, VCFFileReader, VCFFilterHeaderLine, VCFFormatHeaderLine, VCFHeader,
            VCFHeaderLineCount, VCFHeaderLineType, VCFReader, VCFSiteReader,
        },
    },
};

enum FilterInput {
    Full(VCFFileReader),
    Text(VCFCallsReader),
    Binary(VCFSiteReader),
}

// Only the default thresholds on a validated binary row can take this path.
// The site is already PASS, its FS and QD are scalar numbers, and no sample
// can gain a genotype filter. A partial call or an overflowing AD sum must
// still reach the original Java-equivalent filter, including its failures.
fn unchanged_binary_site(header: &VCFHeader, text: &str) -> bool {
    for key in ["FS", "QD"] {
        if header.getInfoHeaderLine(key).is_some_and(|line| {
            !matches!(
                line.getType(),
                VCFHeaderLineType::Float | VCFHeaderLineType::Integer
            ) || !line.isFixedCount()
                || line.getCount().ok() != Some(1)
        }) {
            return false;
        }
    }
    let mut columns = text.split('\t');
    if columns.nth(6) != Some("PASS") {
        return false;
    }
    let Some(schema) = columns.nth(1) else {
        return false;
    };
    // The BCF projection admits only nonnegative integers and a validated
    // diploid GT. An absent GQ or DP acts as -1, even at a zero threshold.
    let keys = || schema.split(':');
    if !keys().any(|k| k == "DP") || !keys().any(|k| k == "GQ") || keys().any(|k| k == "FT") {
        return false;
    }
    let ad = keys().position(|k| k == "AD");
    let mut total = 0i32;
    for call in columns {
        if call.contains('.') {
            return false;
        }
        if let Some(i) = ad {
            let Some(depths) = call.split(':').nth(i) else {
                return false;
            };
            let Some((a, b)) = depths.split_once(',') else {
                return false;
            };
            for depth in [a, b] {
                let Some(sum) = depth.parse::<i32>().ok().and_then(|v| total.checked_add(v)) else {
                    return false;
                };
                total = sum;
            }
        }
    }
    true
}

pub struct FilterVcf {
    pub create_index: bool,
    pub min_ab: f64,
    pub min_dp: i32,
    pub min_gq: i32,
    pub max_fs: f64,
    pub min_qd: f64,
}

impl Default for FilterVcf {
    fn default() -> Self {
        Self::new()
    }
}

#[allow(non_snake_case)]
impl FilterVcf {
    pub fn new() -> Self {
        Self {
            create_index: true,
            min_ab: 0.0,
            min_dp: 0,
            min_gq: 0,
            max_fs: f64::MAX,
            min_qd: 0.0,
        }
    }
    pub fn doWork(&self, input: &str, output: &str, script: Option<&str>) -> NativeResult<i32> {
        check_files(&[input], Some(output))?;
        let allow_plan =
            script.is_none() && (output.ends_with(".vcf") || output.ends_with(".vcf.gz"));
        let mut reader = if allow_plan && self.max_fs >= 0.0 && !VCFFileReader::isBCF(input) {
            let path = std::path::Path::new(input);
            let project = super::filter_applying_variant_iterator::standard_projection(
                self.min_ab,
                self.min_dp,
                self.min_gq,
            );
            let r = VCFCallsReader::openWithCheckedCalls(path, project)?;
            check_compressed_header(path)?;
            FilterInput::Text(r)
        } else if allow_plan
            && VCFFileReader::isBCF(input)
            && self.max_fs == f64::MAX
            && self.min_qd == 0.0
            && self.min_ab == 0.0
            && self.min_dp == 0
            && self.min_gq == 0
        {
            let path = std::path::Path::new(input);
            let reader =
                VCFFileReader::openSelectedBinarySites(path, false, unchanged_binary_site)?;
            check_compressed_header(path)?;
            FilterInput::Binary(reader)
        } else {
            FilterInput::Full(open_variant_reader(input, false)?)
        };
        let result = (|| -> NativeResult<i32> {
            let mut header = match &reader {
                FilterInput::Full(r) => r.getFileHeader(),
                FilterInput::Text(r) => r.getFileHeader(),
                FilterInput::Binary(r) => r.getHeader().expect("checked binary header"),
            }
            .clone();
            let mut filters: Vec<Box<dyn VariantFilter>> = vec![
                Box::new(AlleleBalanceFilter::new(self.min_ab)),
                Box::new(FisherStrandFilter::new(self.max_fs)),
                Box::new(QdFilter::new(self.min_qd)),
            ];
            if let Some(file) = script {
                filters.push(Box::new(VariantContextJavascriptFilter::new(
                    file, &header,
                )?));
            }
            let gt_filters: Vec<Box<dyn GenotypeFilter>> = vec![
                Box::new(GenotypeQualityFilter::new(self.min_gq)),
                Box::new(DepthFilter::new(self.min_dp)),
            ];
            let limits = matches!(&reader, FilterInput::Text(_)).then_some((
                self.min_ab,
                self.min_dp,
                self.min_gq,
            ));
            let cursor = match &mut reader {
                FilterInput::Full(r) => FilterCursor::Full(r.iterator()?),
                FilterInput::Text(r) => FilterCursor::Text(r.iterator()?),
                FilterInput::Binary(r) => FilterCursor::Binary(r.iterator()?),
            };
            let mut builder = VariantContextWriterBuilder::new();
            builder.modifyOption(Options::INDEX_ON_THE_FLY, self.create_index);
            // The original performs this check even when indexing is disabled.
            if Self::isVcfOrBcf(output) {
                let dictionary=header.getSequenceDictionary()?.ok_or(
                    "picard.PicardException: The input vcf must have a sequence dictionary in order to create indexed vcf or bcfs."
                )?;
                builder.setReferenceDictionary(Some(dictionary));
            }
            let mut writer = builder.setOutputFile(output)?.build()?;
            let writing = (|| -> NativeResult<()> {
                header.addMetaDataLine(VCFFilterHeaderLine::new(
                    "AllGtsFiltered",
                    "Site filtered out because all genotypes are filtered out.",
                )?);
                header.addMetaDataLine(VCFFormatHeaderLine::new(
                    "FT",
                    VCFHeaderLineCount::UNBOUNDED,
                    VCFHeaderLineType::String,
                    "Genotype filters.",
                )?);
                for filter in &filters {
                    for line in filter.headerLines()? {
                        header.addMetaDataLine(line);
                    }
                }
                writer.writeHeader(&header)?;
                let mut plan = if allow_plan {
                    TextCallPlan::new(&header, limits)
                } else {
                    None
                };
                let mut rows =
                    FilterApplyingVariantIterator::withCursor(cursor, filters, gt_filters);
                while rows.hasNext() {
                    rows.writeNext(writer.as_mut(), script.is_none(), plan.as_mut())?;
                }
                Ok(())
            })();
            // Java closes the writer in finally, even after a malformed record.
            // This can finalize an index containing only a prefix of the input.
            writer.close()?;
            writing?;
            Ok(0)
        })();
        match &mut reader {
            FilterInput::Full(r) => r.close()?,
            FilterInput::Text(r) => r.close()?,
            FilterInput::Binary(r) => r.close()?,
        }
        result
    }

    fn isVcfOrBcf(path: &str) -> bool {
        path.ends_with(IOUtil::VCF_FILE_EXTENSION) || path.ends_with(IOUtil::BCF_FILE_EXTENSION)
    }
}

struct VariantContextJavascriptFilter {
    engine: JavascriptVariantFilter,
    filter_name: String,
    script_file: String,
}
impl VariantContextJavascriptFilter {
    fn new(script: &str, header: &VCFHeader) -> NativeResult<Self> {
        let file = std::fs::File::open(script)
            .map_err(|e| format!("picard.PicardException: javascript-related error: {e}"))?;
        let engine = JavascriptVariantFilter::fromReader(file, header)?;
        let mut filter_name = IOUtil::basename(script);
        if filter_name.is_empty() {
            filter_name = "JSFILTER".into();
        }
        Ok(Self {
            engine,
            filter_name,
            script_file: script.into(),
        })
    }
}

#[allow(non_snake_case)]
impl VariantFilter for VariantContextJavascriptFilter {
    fn filter(&self, ctx: &VariantContext) -> NativeResult<Option<&str>> {
        Ok((!self.engine.tryTest(ctx)?).then_some(self.filter_name.as_str()))
    }
    fn headerLines(&self) -> NativeResult<Vec<VCFFilterHeaderLine>> {
        Ok(vec![VCFFilterHeaderLine::new(
            &self.filter_name,
            &format!("Variant Filtered by Javascript file {}", self.script_file),
        )?])
    }
}
