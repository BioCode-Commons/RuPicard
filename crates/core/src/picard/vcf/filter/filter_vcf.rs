//! Port of picard/vcf/filter/FilterVcf.java (owner T28).
use super::super::vcf_format_converter::open_variant_reader;
use super::{
    allele_balance_filter::AlleleBalanceFilter, depth_filter::DepthFilter,
    filter_applying_variant_iterator::FilterApplyingVariantIterator,
    fisher_strand_filter::FisherStrandFilter, genotype_filter::GenotypeFilter,
    genotype_quality_filter::GenotypeQualityFilter, qd_filter::QdFilter,
    variant_filter::VariantFilter,
};
use crate::helpers::exceptions::{self, caused};
use crate::helpers::progress::position_logger;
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
            VCFFilterHeaderLine, VCFFormatHeaderLine, VCFHeader, VCFHeaderLineCount,
            VCFHeaderLineType, VCFReader,
        },
    },
};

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
        let mut reader = open_variant_reader(input, false)?;
        let result = (|| -> NativeResult<i32> {
            let mut header = reader.getFileHeader().clone();
            let mut filters: Vec<Box<dyn VariantFilter>> = vec![
                Box::new(AlleleBalanceFilter::new(self.min_ab)),
                Box::new(FisherStrandFilter::new(self.max_fs)),
                Box::new(QdFilter::new(self.min_qd)),
            ];
            // The original adds these lines after it has created the script
            // filter, to the header object that the script refers to.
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
            if let Some(file) = script {
                filters.push(Box::new(VariantContextJavascriptFilter::new(
                    file,
                    &mut header,
                )?));
            }
            let gt_filters: Vec<Box<dyn GenotypeFilter>> = vec![
                Box::new(GenotypeQualityFilter::new(self.min_gq)),
                Box::new(DepthFilter::new(self.min_dp)),
            ];
            let cursor = reader.streamingIterator()?;
            let mut builder = VariantContextWriterBuilder::new();
            builder.modifyOption(Options::INDEX_ON_THE_FLY, self.create_index);
            // The original performs this check even when indexing is disabled.
            if Self::isVcfOrBcf(output) {
                let dictionary=header.getSequenceDictionary()?.ok_or_else(|| exceptions::error("picard.PicardException", "The input vcf must have a sequence dictionary in order to create indexed vcf or bcfs."))?;
                builder.setReferenceDictionary(Some(dictionary));
            }
            let mut writer = builder.setOutputFile(output)?.build()?;
            let writing = (|| -> NativeResult<()> {
                writer.writeHeader(&header)?;
                let mut rows = FilterApplyingVariantIterator::new(cursor, filters, gt_filters)
                    .keepText(&header);
                let mut progress = position_logger("FilterVcf", 100_000, "Processed", "Variants");
                while rows.hasNext() {
                    let vc = rows.next()?;
                    progress.recordPosition(Some(vc.getContig()), vc.getStart());
                    writer.add(vc)?;
                }
                Ok(())
            })();
            // Java closes the writer in finally, even after a malformed record.
            // This can finalize an index containing only a prefix of the input.
            writer.close()?;
            writing?;
            Ok(0)
        })();
        reader.close()?;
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
    /// Adds the line of this filter to the header that the script will see.
    fn new(script: &str, header: &mut VCFHeader) -> NativeResult<Self> {
        let file = exceptions::file_input_stream(script)
            .map_err(|e| caused(exceptions::picard_error("javascript-related error"), e))?;
        let mut filter_name = IOUtil::basename(script);
        if filter_name.is_empty() {
            filter_name = "JSFILTER".into();
        }
        header.addMetaDataLine(Self::header_line(&filter_name, script)?);
        Ok(Self {
            engine: JavascriptVariantFilter::fromReader(file, header)?,
            filter_name,
            script_file: script.into(),
        })
    }
    fn header_line(name: &str, script: &str) -> NativeResult<VCFFilterHeaderLine> {
        Ok(VCFFilterHeaderLine::new(
            name,
            &format!("Variant Filtered by Javascript file {script}"),
        )?)
    }
}

#[allow(non_snake_case)]
impl VariantFilter for VariantContextJavascriptFilter {
    fn filter(&self, ctx: &VariantContext) -> NativeResult<Option<&str>> {
        Ok((!self.engine.tryTest(ctx)?).then_some(self.filter_name.as_str()))
    }
    fn headerLines(&self) -> NativeResult<Vec<VCFFilterHeaderLine>> {
        Ok(vec![Self::header_line(
            &self.filter_name,
            &self.script_file,
        )?])
    }
}
