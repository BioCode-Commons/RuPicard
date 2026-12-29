//! Port of picard/vcf/GenotypeConcordance.java (owner T26).
use super::{
    by_interval_list_variant_context_iterator::ByIntervalListVariantContextIterator,
    fix_vcf_header::in_hash_set_order,
    genotype_concordance_contingency_metrics::GenotypeConcordanceContingencyMetrics as Contingency,
    genotype_concordance_counts::GenotypeConcordanceCounts as Counts,
    genotype_concordance_detail_metrics::GenotypeConcordanceDetailMetrics as Detail,
    genotype_concordance_scheme::GenotypeConcordanceScheme as Scheme,
    genotype_concordance_scheme_factory::GenotypeConcordanceSchemeFactory as Factory,
    genotype_concordance_state_codes::GenotypeConcordanceStateCodes as Code,
    genotype_concordance_states::{CALL_MAP, CallState, TRUTH_MAP, TruthAndCallStates, TruthState},
    genotype_concordance_summary_metrics::GenotypeConcordanceSummaryMetrics as Summary,
    paired_variant_sub_context_iterator::{PairedVariantSubContextIterator, VariantRows, VcfTuple},
    vcf_format_converter::open_variant_reader,
};
use crate::helpers::progress::position_logger;
use crate::helpers::{exceptions, lifecycle};
use crate::picard::{
    cmdline::command_line_program::{
        NativeResult, check_files, check_files_read_before, local_path, warn_if_replaced,
    },
    util::sequence_dictionary_utils::SequenceDictionaryUtils,
};
use ruhtsjdk::htsjdk::{
    samtools::{
        metrics::{MetricBase, MetricField, MetricsFile},
        util::{FormatValue, IOUtil, IntervalList},
    },
    tribble::Tribble,
    variant::{
        variantcontext::{
            Allele, Genotype, GenotypeBuilder, GenotypesContext, VariantAttribute, VariantContext,
            VariantContextBuilder, VariantType,
            writer::{Options, VariantContextWriter, VariantContextWriterBuilder},
        },
        vcf::{
            VCFFileReader, VCFHeader, VCFHeaderLineCount, VCFHeaderLineType, VCFInfoHeaderLine,
            VCFReader,
        },
    },
};
use rupicard_jdk::java::util::hash_map::JavaHashMap;
use std::{path::Path, sync::Arc};

pub struct GenotypeConcordance<'a> {
    pub truth_vcf: &'a str,
    pub call_vcf: &'a str,
    pub truth_sample: Option<&'a str>,
    pub call_sample: Option<&'a str>,
    pub output: &'a str,
    pub output_vcf: bool,
    pub intervals: &'a [String],
    pub intersect_intervals: bool,
    pub min_gq: i32,
    pub min_dp: i32,
    pub output_all_rows: bool,
    pub use_vcf_index: bool,
    pub missing_sites_hom_ref: bool,
    pub ignore_filter_status: bool,
    pub headers: MetricsFile<i32>,
    pub snp_counter: Option<Counts>,
    pub indel_counter: Option<Counts>,
}

// Equivalence: EQP-VCF-STATES
struct Classification {
    states: TruthAndCallStates,
    output_alleles: Option<Alleles>,
}

fn sample(header: &VCFHeader, provided: Option<&str>, role: &str) -> NativeResult<String> {
    if let Some(name) = provided {
        return Ok(name.to_owned());
    }
    if header.getNGenotypeSamples() > 1 {
        return Err(exceptions::error(
            "picard.PicardException",
            format!("{role}_SAMPLE is required when the {role}_VCF has more than one sample"),
        )
        .into());
    }
    header.getGenotypeSamples().first().cloned().ok_or_else(|| {
        exceptions::error(
            "java.lang.IndexOutOfBoundsException",
            "Index 0 out of bounds for length 0",
        )
        .into()
    })
}

fn rows<'a>(
    reader: &'a mut VCFFileReader,
    intervals: Option<&IntervalList>,
) -> NativeResult<VariantRows<'a>> {
    if let Some(list) = intervals {
        let mut it = ByIntervalListVariantContextIterator::new(reader, list)?;
        Ok(Box::new(std::iter::from_fn(move || {
            it.hasNext().then(|| it.next())
        })))
    } else {
        let rows = reader.streamingIterator()?;
        Ok(Box::new(rows.map(|item| item.map_err(Into::into))))
    }
}

fn metric(name: &str, columns: &[&str], values: Vec<FormatValue>) -> MetricBase {
    debug_assert_eq!(columns.len(), values.len());
    MetricBase::withFields(
        format!("picard.vcf.{name}"),
        columns
            .iter()
            .zip(values)
            .map(|(key, value)| MetricField::new(*key, value)),
    )
}

#[allow(non_snake_case)]
impl GenotypeConcordance<'_> {
    pub const SUMMARY_METRICS_FILE_EXTENSION: &'static str =
        ".genotype_concordance_summary_metrics";
    pub const DETAILED_METRICS_FILE_EXTENSION: &'static str =
        ".genotype_concordance_detail_metrics";
    pub const CONTINGENCY_METRICS_FILE_EXTENSION: &'static str =
        ".genotype_concordance_contingency_metrics";
    pub const OUTPUT_VCF_FILE_EXTENSION: &'static str = ".genotype_concordance.vcf.gz";
    pub const CONTINGENCY_STATE_TAG: &'static str = "CONC_ST";
    pub const OUTPUT_VCF_TRUTH_SAMPLE_NAME: &'static str = "truth";
    pub const OUTPUT_VCF_CALL_SAMPLE_NAME: &'static str = "call";

    pub fn getSnpCounter(&self) -> Option<&Counts> {
        self.snp_counter.as_ref()
    }
    pub fn getIndelCounter(&self) -> Option<&Counts> {
        self.indel_counter.as_ref()
    }

    pub fn customCommandLineValidation(&mut self) -> NativeResult<Option<Vec<String>>> {
        let truth = local_path(self.truth_vcf)?;
        let call = local_path(self.call_vcf)?;
        IOUtil::assertFileIsReadable(&truth)?;
        IOUtil::assertFileIsReadable(&call)?;
        self.use_vcf_index |= !self.intervals.is_empty();
        let mut errors = Vec::new();
        if self.use_vcf_index {
            for (name, path) in [("TRUTH", &truth), ("CALL", &call)] {
                if !Self::indexExists(path)? {
                    errors.push(format!("The index file was not found for the {name} VCF.  Note that if intervals are specified, the VCF files must be indexed."));
                }
            }
        }
        if self.missing_sites_hom_ref && self.intervals.is_empty() {
            errors.push("You cannot use the MISSING_HOM option without also supplying an interval list over which missing sites are considered confident homozygous reference calls.".into());
        }
        Ok((!errors.is_empty()).then_some(errors))
    }
    fn indexExists(path: &Path) -> NativeResult<bool> {
        Ok(Tribble::indexPath(path)?.exists() || Tribble::tabixIndexPath(path)?.exists())
    }
    fn metrics(&self) -> MetricsFile<i32> {
        let mut file = MetricsFile::new();
        for header in self.headers.getHeaders() {
            file.addHeader(header.clone());
        }
        file
    }

    // Equivalence: EQP-VCF-STATES
    pub fn doWork(&mut self) -> NativeResult<i32> {
        let prefix = self.output;
        let summary_path = format!("{prefix}{}", Self::SUMMARY_METRICS_FILE_EXTENSION);
        let detail_path = format!("{prefix}{}", Self::DETAILED_METRICS_FILE_EXTENSION);
        let contingency_path = format!("{prefix}{}", Self::CONTINGENCY_METRICS_FILE_EXTENSION);
        let truth_path = local_path(self.truth_vcf)?;
        let call_path = local_path(self.call_vcf)?;
        let operands = [
            truth_path.to_str().ok_or("Non-UTF8 truth path")?,
            call_path.to_str().ok_or("Non-UTF8 call path")?,
        ];
        for path in [&summary_path, &detail_path, &contingency_path] {
            check_files_read_before(&operands, path)?;
            warn_if_replaced(self.intervals, path);
        }
        let scheme = Factory::getScheme(self.missing_sites_hom_ref);
        let mut intervals: Option<IntervalList> = None;
        let mut interval_dictionary = None;
        let log = lifecycle::log("GenotypeConcordance");
        if !self.intervals.is_empty() {
            log.info(["Starting to load intervals list(s)."]);
        }
        let mut genome_base_count = 0;
        for raw in self.intervals {
            let path = local_path(raw)?;
            IOUtil::assertFileIsReadable(&path)?;
            let current = IntervalList::fromPath(path)?;
            if genome_base_count == 0 {
                let dict = current.getHeader().getSequenceDictionary();
                genome_base_count = dict.getReferenceLength();
                interval_dictionary = Some(dict.clone());
            }
            intervals = Some(match intervals {
                None => current,
                Some(old) if self.intersect_intervals => old.intersection(&current)?,
                Some(old) => old.union(&current)?,
            });
        }
        let intervals = intervals.map(|x| x.uniqued()).transpose()?;
        if intervals.is_some() {
            log.info(["Finished loading up intervals list(s)."]);
        }
        // The tuples that belong to neither counter, by the types of truth and call
        let mut uncovered: Vec<((VariantType, VariantType), i32)> = Vec::new();
        let mut truth = open_variant_reader(&truth_path, self.use_vcf_index)?;
        let mut call = open_variant_reader(&call_path, self.use_vcf_index)?;
        let th = truth.getFileHeader();
        let ch = call.getFileHeader();
        let ts = sample(th, self.truth_sample, "TRUTH")?;
        let cs = sample(ch, self.call_sample, "CALL")?;
        for (header, file, name) in [(th, self.truth_vcf, &ts), (ch, self.call_vcf, &cs)] {
            if !header.getGenotypeSamples().contains(name) {
                return Err(exceptions::error(
                    "picard.PicardException",
                    format!("File {file} does not contain genotypes for sample {name}"),
                )
                .into());
            }
        }
        let dictionary = th.getSequenceDictionary()?;
        SequenceDictionaryUtils::assertSequenceDictionariesEqual(
            dictionary.as_ref(),
            self.truth_vcf,
            ch.getSequenceDictionary()?.as_ref(),
            self.call_vcf,
        )?;
        let mut writer = self.getVariantContextWriter(th, ch, &operands)?;
        if intervals.is_some() {
            SequenceDictionaryUtils::assertSequenceDictionariesEqual(
                interval_dictionary.as_ref(),
                "provided intervals",
                dictionary.as_ref(),
                self.truth_vcf,
            )?;
        }
        {
            let left = rows(&mut truth, intervals.as_ref())?;
            let right = rows(&mut call, intervals.as_ref())?;
            let mut paired =
                PairedVariantSubContextIterator::new(left, &ts, right, &cs, dictionary.as_ref())?;
            self.snp_counter = Some(Counts::new());
            self.indel_counter = Some(Counts::new());
            let mut progress =
                position_logger("GenotypeConcordance", 10_000, "checked", "variants");
            log.info(["Starting iteration over variants."]);
            while paired.hasNext() {
                let tuple = paired.next()?;
                let truth = tuple.left_variant_context.as_ref();
                let call = tuple.right_variant_context.as_ref();
                let classification = Self::classify(
                    truth,
                    &ts,
                    call,
                    &cs,
                    self.min_gq,
                    self.min_dp,
                    self.ignore_filter_status,
                )?;
                let counted = Self::count_states(
                    truth,
                    call,
                    classification.states,
                    self.snp_counter.as_mut(),
                    self.indel_counter.as_mut(),
                );
                if !counted {
                    let types = [truth, call]
                        .map(|vc| vc.map_or(VariantType::NO_VARIATION, VariantContext::getType));
                    let types = (types[0], types[1]);
                    match uncovered.iter_mut().find(|(known, _)| *known == types) {
                        Some((_, count)) => *count = count.wrapping_add(1),
                        None => uncovered.push((types, 1)),
                    }
                }
                if let Some(out) = &mut writer {
                    self.writeVcfTuple(&tuple, classification, out, &scheme, &ts, &cs)?;
                }
                if let Some(vc) = truth.or(call) {
                    progress.recordPosition(Some(vc.getContig()), vc.getStart());
                }
            }
        }
        // The metrics come after all full blocks, as in Java. This matters if a link makes the VCF and a metrics file one file, or if a
        // block cannot be written.
        if let Some(out) = &mut writer {
            out.settle()?;
        }

        if self.missing_sites_hom_ref {
            let bases = intervals
                .as_ref()
                .ok_or("Missing interval list")?
                .getBaseCount();
            for counts in [&mut self.snp_counter, &mut self.indel_counter]
                .into_iter()
                .flatten()
            {
                Self::addMissingTruthAndMissingCallStates(counts.getCounterSize(), bases, counts);
            }
        }

        let groups = [
            (
                VariantType::SNP,
                self.snp_counter.as_ref().ok_or("Uninitialized counter")?,
            ),
            (
                VariantType::INDEL,
                self.indel_counter.as_ref().ok_or("Uninitialized counter")?,
            ),
        ];
        let mut summary = self.metrics();
        for (kind, counts) in groups {
            let m = Summary::fromCounts(kind, counts, &ts, &cs, self.missing_sites_hom_ref)?;
            summary.addMetric(metric(
                "GenotypeConcordanceSummaryMetrics",
                Summary::columns(),
                m.values(),
            ));
        }
        summary
            .writeFile(&summary_path)
            .map_err(|e| exceptions::metrics_file(&summary_path, e))?;
        let mut detail = self.metrics();
        for (kind, counts) in groups {
            Self::outputDetailMetricsFile(
                kind,
                &mut detail,
                counts,
                &ts,
                &cs,
                self.missing_sites_hom_ref,
                self.output_all_rows,
            )?;
        }
        detail
            .writeFile(&detail_path)
            .map_err(|e| exceptions::metrics_file(&detail_path, e))?;
        let mut contingency = self.metrics();
        for (kind, counts) in groups {
            let m = Contingency::fromCounts(kind, counts, &ts, &cs, self.missing_sites_hom_ref)?;
            contingency.addMetric(metric(
                "GenotypeConcordanceContingencyMetrics",
                Contingency::columns(),
                m.values(),
            ));
        }
        contingency
            .writeFile(&contingency_path)
            .map_err(|e| exceptions::metrics_file(&contingency_path, e))?;
        // Java prints a `HashMap` with these keys, which came in this order.
        let mut conditions = JavaHashMap::new();
        for ((truth, call), count) in uncovered {
            conditions.put(format!("{truth} {call}"), count);
        }
        for (condition, count) in &conditions {
            log.info([format!(
                "Uncovered truth/call Variant Context Type Counts: {condition} {count}"
            )]);
        }
        call.close()?;
        truth.close()?;
        if let Some(mut out) = writer {
            out.close()?;
        }
        Ok(0)
    }

    fn getVariantContextWriter(
        &self,
        truth: &VCFHeader,
        call: &VCFHeader,
        inputs: &[&str],
    ) -> NativeResult<Option<Box<dyn VariantContextWriter>>> {
        if !self.output_vcf {
            return Ok(None);
        }
        let path = format!("{}{}", self.output, Self::OUTPUT_VCF_FILE_EXTENSION);
        check_files(inputs, Some(&path))?;
        warn_if_replaced(self.intervals, &path);
        let mut builder = VariantContextWriterBuilder::new();
        builder
            .setOutputFile(&path)?
            .setReferenceDictionary(call.getSequenceDictionary()?)
            .setOption(Options::ALLOW_MISSING_FIELDS_IN_HEADER)
            .setOption(Options::INDEX_ON_THE_FLY);
        let mut out = builder.build()?;
        let mut lines = call.getMetaDataInInputOrder();
        lines.extend(truth.getMetaDataInInputOrder());
        lines.push(
            VCFInfoHeaderLine::new(
                Self::CONTINGENCY_STATE_TAG,
                VCFHeaderLineCount::UNBOUNDED,
                VCFHeaderLineType::String,
                "The genotype concordance contingency state(s)",
            )?
            .into(),
        );
        // Picard first unions declarations in a set. The VCF writer
        // compares contigs by index alone, so the first declaration at
        // that index wins, including its optional assembly.
        let lines = in_hash_set_order(Vec::new(), lines);
        out.writeHeader(&VCFHeader::fromMetaDataAndSamples(
            lines,
            vec![
                Self::OUTPUT_VCF_CALL_SAMPLE_NAME.into(),
                Self::OUTPUT_VCF_TRUTH_SAMPLE_NAME.into(),
            ],
        )?)?;
        Ok(Some(out))
    }

    // Equivalence: EQP-VCF-STATES
    fn writeVcfTuple(
        &self,
        tuple: &VcfTuple,
        classification: Classification,
        writer: &mut dyn VariantContextWriter,
        scheme: &Scheme,
        ts: &str,
        cs: &str,
    ) -> NativeResult<()> {
        let truth = tuple.left_variant_context.as_ref();
        let call = tuple.right_variant_context.as_ref();
        if truth.is_some_and(VariantContext::isSymbolic)
            || call.is_some_and(VariantContext::isSymbolic)
        {
            return Ok(());
        }
        let alleles = match classification.output_alleles {
            Some(alleles) => alleles,
            None => Self::normalizeAlleles(truth, ts, call, cs, self.ignore_filter_status)?,
        };
        if alleles.all_alleles.0.is_empty() {
            return Ok(());
        }
        let initial = call.or(truth).ok_or_else(|| {
            exceptions::error(
                "java.lang.IllegalStateException",
                "Both truth and call contexts are null!",
            )
        })?;
        let all = alleles.asList()?;
        let mut site = Vec::new();
        for a in &all {
            if !a.isNoCall() && !site.contains(a) {
                site.push(a.clone());
            }
        }
        let mut vc = VariantContextBuilder::withLocation(
            initial.getSource().unwrap_or_default(),
            initial.getContig(),
            initial.getStart().into(),
            initial.getEnd().into(),
            site,
        );
        vc.computeEndFromAlleles(&all, initial.getStart())?
            .log10PError(initial.getLog10PError());
        let mut genotypes = Vec::with_capacity(2);
        Self::addToGenotypes(
            &mut genotypes,
            truth,
            ts,
            Self::OUTPUT_VCF_TRUTH_SAMPLE_NAME,
            &all,
            alleles.truthAlleles()?,
            self.missing_sites_hom_ref,
        )?;
        Self::addToGenotypes(
            &mut genotypes,
            call,
            cs,
            Self::OUTPUT_VCF_CALL_SAMPLE_NAME,
            &all,
            alleles.callAlleles()?,
            false,
        )?;
        vc.genotypes(GenotypesContext::fromGenotypes(genotypes));
        let values = scheme
            .getConcordanceStateArrayFor(classification.states)
            .ok_or_else(|| {
                exceptions::error("java.lang.NullPointerException", "Missing scheme tuple")
            })?;
        vc.attribute(
            Self::CONTINGENCY_STATE_TAG,
            VariantAttribute::List(
                values
                    .iter()
                    .map(|s| VariantAttribute::String(s.name().into()))
                    .collect(),
            ),
        );
        writer.add(vc.makeOwned()?)?;
        Ok(())
    }
    fn addToGenotypes(
        out: &mut Vec<Arc<Genotype>>,
        ctx: Option<&VariantContext>,
        input: &str,
        output: &str,
        all: &[Allele],
        alleles: Vec<Allele>,
        hom_ref: bool,
    ) -> NativeResult<()> {
        let mut builder = if let Some(ctx) = ctx.filter(|_| !alleles.is_empty()) {
            let gt = ctx.getGenotype(input)?.ok_or("Missing genotype")?;
            let mut b = GenotypeBuilder::fromGenotype(gt);
            b.alleles(alleles);
            if !gt.hasAnyAttribute("GT") {
                b.attribute("GT", ".")?;
            }
            b
        } else {
            let mut b = GenotypeBuilder::new();
            let allele = if hom_ref {
                all[0].clone()
            } else {
                Allele::NO_CALL
            };
            b.alleles(vec![allele; 2]);
            b
        };
        builder.name(output);
        out.push(builder.make().into());
        Ok(())
    }

    pub fn classifyVariants(
        truth: Option<&VariantContext>,
        ts: &str,
        call: Option<&VariantContext>,
        cs: &str,
        min_gq: i32,
        min_dp: i32,
        ignore: bool,
    ) -> NativeResult<bool> {
        Self::classifyVariantsWithCounters(truth, ts, call, cs, None, None, min_gq, min_dp, ignore)
    }

    #[allow(clippy::too_many_arguments)]
    pub fn classifyVariantsWithCounters(
        truth: Option<&VariantContext>,
        ts: &str,
        call: Option<&VariantContext>,
        cs: &str,
        snp: Option<&mut Counts>,
        indel: Option<&mut Counts>,
        min_gq: i32,
        min_dp: i32,
        ignore: bool,
    ) -> NativeResult<bool> {
        let pair = Self::determineState(truth, ts, call, cs, min_gq, min_dp, ignore)?;
        Ok(Self::count_states(truth, call, pair, snp, indel))
    }

    // Equivalence: EQP-VCF-STATES
    // GenotypeConcordance.java:632-682, classifyVariantsWithCounters
    // after determineState. The main loop already has the state pair.
    fn count_states(
        truth: Option<&VariantContext>,
        call: Option<&VariantContext>,
        pair: TruthAndCallStates,
        snp: Option<&mut Counts>,
        indel: Option<&mut Counts>,
    ) -> bool {
        use VariantType::{INDEL, MIXED, NO_VARIATION, SNP};
        let a = truth.map_or(NO_VARIATION, VariantContext::getType);
        let b = call.map_or(NO_VARIATION, VariantContext::getType);
        let counter = match (a, b) {
            (SNP, SNP | MIXED | NO_VARIATION) | (MIXED | NO_VARIATION, SNP) => snp,
            (INDEL, INDEL | MIXED | NO_VARIATION) | (MIXED | NO_VARIATION, INDEL) => indel,
            _ => return false,
        };
        if let Some(counts) = counter {
            counts.increment(pair);
        }
        true
    }

    pub fn addMissingTruthAndMissingCallStates(variants: f64, bases: i64, counts: &mut Counts) {
        counts.incrementBy(
            TruthAndCallStates::new(TruthState::MISSING, CallState::MISSING),
            bases as f64 - variants,
        );
    }

    pub fn outputDetailMetricsFile(
        kind: VariantType,
        metrics: &mut MetricsFile<i32>,
        counts: &Counts,
        ts: &str,
        cs: &str,
        missing: bool,
        all: bool,
    ) -> NativeResult<()> {
        let scheme = Factory::getScheme(missing);
        scheme.validateScheme()?;
        for t in TruthState::ALL {
            for c in CallState::ALL {
                let count = counts.getCount(t, c);
                let values = scheme.getContingencyStateString(t, c)?;
                if count > 0 || all {
                    let row = Detail::new(kind, ts, cs, t, c, count, values);
                    metrics.addMetric(metric(
                        "GenotypeConcordanceDetailMetrics",
                        Detail::columns(),
                        row.values(),
                    ));
                }
            }
        }
        Ok(())
    }
}

/// Store references to the canonical strings as indexes, including the
/// reference at index zero. A missing genotype has no index in the set.
pub struct Alleles {
    pub all_alleles: OrderedSet<String>,
    pub truth: [i32; 2],
    pub call: [i32; 2],
}

#[allow(non_snake_case)]
impl Alleles {
    pub fn new(
        all: OrderedSet<String>,
        t1: Option<&str>,
        t2: Option<&str>,
        c1: Option<&str>,
        c2: Option<&str>,
    ) -> NativeResult<Self> {
        if t1.is_none() && t2.is_some() {
            return Err(exceptions::error(
                "java.lang.IllegalStateException",
                "truthAllele2 should be null if truthAllele1 is null.",
            )
            .into());
        }
        if c1.is_none() && c2.is_some() {
            return Err(exceptions::error(
                "java.lang.IllegalStateException",
                "callAllele2 should be null if callAllele1 is null.",
            )
            .into());
        }
        let index = |s: Option<&str>| -> NativeResult<i32> {
            let Some(s) = s else { return Ok(-1) };
            Ok(all
                .0
                .iter()
                .position(|a| a == s)
                .ok_or("Missing allele in ordered set")? as i32)
        };
        Ok(Self {
            truth: [index(t1)?, index(t2)?],
            call: [index(c1)?, index(c2)?],
            all_alleles: all,
        })
    }
    pub fn asList(&self) -> NativeResult<Vec<Allele>> {
        self.all_alleles
            .0
            .iter()
            .enumerate()
            .map(|(i, s)| Ok(Allele::create(s.as_str(), i == 0)?))
            .collect()
    }
    fn pair(&self, indices: [i32; 2]) -> NativeResult<Vec<Allele>> {
        if self.all_alleles.0.is_empty() || indices[0] < 0 {
            return Ok(Vec::new());
        }
        indices
            .into_iter()
            .map(|i| {
                let s = self
                    .all_alleles
                    .0
                    .get(i as usize)
                    .ok_or("Missing second allele")?;
                Ok(Allele::create(s.as_str(), i == 0)?)
            })
            .collect()
    }
    pub fn truthAlleles(&self) -> NativeResult<Vec<Allele>> {
        self.pair(self.truth)
    }
    pub fn callAlleles(&self) -> NativeResult<Vec<Allele>> {
        self.pair(self.call)
    }
}
#[allow(non_snake_case)]
impl GenotypeConcordance<'_> {
    pub fn spliceOrAppendString(destination: &str, to_insert: &str, insert_idx: usize) -> String {
        let mut s = destination.to_owned();
        if s != "*" {
            s.insert_str(insert_idx.min(s.len()), to_insert)
        }
        s
    }
    pub fn normalizeAlleles(
        truth: Option<&VariantContext>,
        ts: &str,
        call: Option<&VariantContext>,
        cs: &str,
        ignore: bool,
    ) -> NativeResult<Alleles> {
        fn read(
            ctx: Option<&VariantContext>,
            sample: &str,
            ignore: bool,
        ) -> NativeResult<Option<(String, [String; 2])>> {
            let Some(ctx) = ctx.filter(|vc| !vc.isMixed() && (ignore || !vc.isFiltered())) else {
                return Ok(None);
            };
            let Some(g) = ctx.getGenotype(sample)? else {
                return Ok(None);
            };
            let [a, b] = g.getAlleles() else {
                return Err(exceptions::error(
                    "java.lang.IllegalStateException",
                    format!(
                        "Genotype for Variant Context: {} does not have exactly 2 alleles",
                        ctx.toString()?
                    ),
                )
                .into());
            };
            Ok(Some((
                ctx.getReference().getBaseString(),
                [a.getBaseString(), b.getBaseString()],
            )))
        }
        let mut t = read(truth, ts, false)?;
        let mut c = read(call, cs, ignore)?;
        if let (Some((tr, ta)), Some((cr, ca))) = (&mut t, &mut c)
            && tr != cr
        {
            let (short, pair, long) = if tr.len() < cr.len() {
                (tr, ta, cr)
            } else {
                (cr, ca, tr)
            };
            let suffix =
                Self::getStringSuffix(long, short, "Ref alleles mismatch").map_err(|_| {
                    exceptions::error(
                        "java.lang.IllegalStateException",
                        format!(
                            "Ref alleles mismatch between: {} and {}",
                            truth.and_then(|v| v.toString().ok()).unwrap_or_default(),
                            call.and_then(|v| v.toString().ok()).unwrap_or_default()
                        ),
                    )
                })?;
            for a in pair {
                if a != "." {
                    *a = Self::spliceOrAppendString(a, suffix, short.len());
                }
            }
            short.push_str(suffix);
        }
        let mut all = OrderedSet(Vec::with_capacity(5));
        if let Some((r, _)) = t.as_ref().or(c.as_ref()) {
            all.smartAdd(r.clone());
        }
        if let Some((_, ta)) = &t {
            for a in ta {
                all.smartAdd(a.clone());
            }
        }
        if let Some((_, ca)) = &c {
            // The first alternate shared with the call takes priority.
            if ca
                .iter()
                .any(|a| all.0.iter().position(|s| s == a).is_some_and(|i| i > 1))
            {
                all.0.swap(1, 2);
            }
            for a in ca {
                all.smartAdd(a.clone());
            }
        }
        Alleles::new(
            all,
            t.as_ref().map(|p| p.1[0].as_str()),
            t.as_ref().map(|p| p.1[1].as_str()),
            c.as_ref().map(|p| p.1[0].as_str()),
            c.as_ref().map(|p| p.1[1].as_str()),
        )
    }
    fn getStateCode(
        ctx: Option<&VariantContext>,
        sample: &str,
        min_gq: i32,
        min_dp: i32,
    ) -> NativeResult<Option<Code>> {
        let Some(ctx) = ctx else {
            return Ok(Some(Code::MISSING_CODE));
        };
        if ctx.isMixed() {
            return Ok(Some(Code::IS_MIXED_CODE));
        }
        if ctx.isFiltered() {
            return Ok(Some(Code::VC_FILTERED_CODE));
        }
        let gt = ctx.getGenotype(sample)?.ok_or_else(|| {
            exceptions::error("java.lang.NullPointerException", "missing genotype")
        })?;
        Ok(if gt.isNoCall() {
            Some(Code::NO_CALL_CODE)
        } else if gt.isFiltered() {
            Some(Code::GT_FILTERED_CODE)
        } else if gt.getGQ() != -1 && gt.getGQ() < min_gq {
            Some(Code::LOW_GQ_CODE)
        } else if gt.getDP() != -1 && gt.getDP() < min_dp {
            Some(Code::LOW_DP_CODE)
        } else if gt.isMixed() {
            Some(Code::NO_CALL_CODE)
        } else {
            None
        })
    }
    pub fn determineState(
        truth: Option<&VariantContext>,
        ts: &str,
        call: Option<&VariantContext>,
        cs: &str,
        min_gq: i32,
        min_dp: i32,
        ignore: bool,
    ) -> NativeResult<TruthAndCallStates> {
        Ok(Self::classify(truth, ts, call, cs, min_gq, min_dp, ignore)?.states)
    }

    // Equivalence: EQP-VCF-STATES
    // GenotypeConcordance.java:949-1009, determineState. Also return the
    // normalized alleles for the writer when its inputs are identical.
    fn classify(
        truth: Option<&VariantContext>,
        ts: &str,
        call: Option<&VariantContext>,
        cs: &str,
        min_gq: i32,
        min_dp: i32,
        ignore: bool,
    ) -> NativeResult<Classification> {
        let t = Self::getStateCode(truth, ts, min_gq, min_dp)?
            .and_then(|code| TRUTH_MAP.get(&code.ordinal()).copied());
        // Picard clears the site flag without re-running genotype filters.
        let c = Self::getStateCode(call, cs, min_gq, min_dp)?
            .filter(|code| !ignore || *code != Code::VC_FILTERED_CODE)
            .and_then(|code| CALL_MAP.get(&code.ordinal()).copied());
        let alleles = Self::normalizeAlleles(
            truth.filter(|_| t.is_none()),
            ts,
            call.filter(|_| c.is_none()),
            cs,
            ignore,
        )?;
        // A low-quality genotype, for example, can be absent from the
        // state calculation but present in the VCF. Reuse the normalized
        // alleles only when both calls to normalizeAlleles see the same pair.
        let same_inputs = (t.is_none() || truth.is_none()) && (c.is_none() || call.is_none());
        let [a, b] = alleles.truth;
        let t = match t {
            Some(v) => v,
            None if a == b => TruthState::getHom(a)?,
            None => TruthState::getVar(a, b)?,
        };
        let [a, b] = alleles.call;
        let c = match c {
            Some(v) => v,
            None if a == b => CallState::getHom(a)?,
            None => CallState::getHet(a, b)?,
        };
        Ok(Classification {
            states: TruthAndCallStates::new(t, c),
            output_alleles: same_inputs.then_some(alleles),
        })
    }
    pub fn getStringSuffix<'s>(long: &'s str, short: &str, error: &str) -> NativeResult<&'s str> {
        long.strip_prefix(short)
            .ok_or_else(|| error.to_owned().into())
    }
}

#[derive(Debug, Default)]
pub struct OrderedSet<T>(pub Vec<T>);
#[allow(non_snake_case)]
impl<T: PartialEq> OrderedSet<T> {
    pub fn smartIndexOf(&mut self, value: T) -> usize {
        if let Some(i) = self.0.iter().position(|s| s == &value) {
            return i;
        }
        self.0.push(value);
        self.0.len() - 1
    }
    pub fn smartAdd(&mut self, value: T) -> bool {
        if self.0.contains(&value) {
            return false;
        }
        self.0.push(value);
        true
    }
}

#[cfg(test)]
mod tests {
    use super::super::vcf_format_converter::VcfFormatConverter;
    use super::*;
    use ruhtsjdk::htsjdk::samtools::{
        Defaults,
        util::{BlockCompressedInputStream, BlockCompressedOutputStream},
    };
    use std::fs::File;
    use std::io::{BufWriter, Read, Write};
    use std::path::PathBuf;

    /// SplitMix64
    struct Random(u64);
    impl Random {
        fn below(&mut self, n: usize) -> usize {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            ((z ^ (z >> 31)) % n as u64) as usize
        }
        fn pick<T: Copy>(&mut self, values: &[T]) -> T {
            values[self.below(values.len())]
        }

        /// A record of a sample. Its reference allele fits to `genome` unless it is faulty.
        fn line(&mut self, contig: usize, at: usize, genome: &[u8], faulty: bool) -> String {
            let length = self.pick(&[1, 1, 1, 2, 3]);
            let mut reference = String::from_utf8(genome[at..at + length].to_vec()).unwrap();
            if faulty && self.below(400) == 0 {
                reference.replace_range(..1, "N");
            }
            let mut alleles = vec![reference.clone()];
            for _ in 0..self.pick(&[0, 1, 1, 1, 1, 1, 1, 2, 2]) {
                let base = self.pick(&["A", "C", "G", "T"]);
                let allele = match self.below(12) {
                    0..6 => format!("{base}{}", &reference[1..]),
                    6..8 => format!("{reference}{base}"),
                    8..10 => reference[..1].to_owned(),
                    10 => "*".to_owned(),
                    _ => "<DEL>".to_owned(),
                };
                if !alleles.contains(&allele) {
                    alleles.push(allele);
                }
            }
            // Only the output could fail at the reference of this one, and it leaves the pair out.
            let hidden = faulty && self.below(150) == 0;
            if hidden {
                reference.replace_range(..1, "N");
                alleles = vec![reference.clone(), "<DEL>".to_owned()];
            }
            let alternates = if alleles.len() == 1 {
                ".".into()
            } else {
                alleles[1..].join(",")
            };
            let filter = self.pick(&[".", "PASS", "PASS", "PASS", "q1", "q1;q2"]);
            let filter = if hidden { "PASS" } else { filter };
            let quality = self.pick(&[".", "50", "0.5"]);
            let mut line = format!("c{contig}\t{}\t.\t{reference}\t{alternates}", at + 1);
            line += &format!("\t{quality}\t{filter}\tDP=9\tGT:GQ:DP:FT:XX");
            let ploidy = if faulty && self.below(300) == 0 {
                2 * self.below(2) + 1
            } else {
                2
            };
            let calls: Vec<_> = (0..ploidy)
                .map(|_| match self.below(12) {
                    0 => ".".to_owned(),
                    1..4 => "0".to_owned(),
                    4..9 => (alleles.len() - 1).to_string(),
                    _ => self.below(alleles.len()).to_string(),
                })
                .collect();
            // Both alternate alleles make some records mixed.
            let calls = match alleles.len() == 3 && ploidy == 2 && self.below(3) == 0 {
                true => ["1", "2"].map(ToOwned::to_owned).to_vec(),
                false => calls,
            };
            line += &format!("\t{}", calls.join(self.pick(&["/", "|"])));
            for values in [
                &[".", "20", "40", "99"][..],
                &[".", "5", "30"],
                // The state of a filtered genotype is known, so its alleles do not count.
                if hidden {
                    &["lowq"]
                } else {
                    &[".", "PASS", "PASS", "lowq"]
                },
                &[".", "x"],
            ] {
                line += &format!(":{}", self.pick(values));
            }
            line + "\n"
        }

        /// Two files over the same bases
        fn pair(&mut self, faulty: bool) -> [String; 2] {
            let mut texts = ["truth0", "call0"].map(|sample| {
                let mut text = "##fileformat=VCFv4.2\n".to_owned();
                for (kind, key, class) in [
                    ("INFO", "DP", "Integer"),
                    ("FORMAT", "GT", "String"),
                    ("FORMAT", "GQ", "Integer"),
                    ("FORMAT", "DP", "Integer"),
                    ("FORMAT", "FT", "String"),
                    ("FORMAT", "XX", "String"),
                ] {
                    text +=
                        &format!("##{kind}=<ID={key},Number=1,Type={class},Description=\"d\">\n");
                }
                for filter in ["q1", "q2"] {
                    text += &format!("##FILTER=<ID={filter},Description=\"d\">\n");
                }
                text += "##contig=<ID=c0,length=200>\n##contig=<ID=c1,length=200>\n";
                text + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + sample + "\n"
            });
            for contig in 0..2 {
                let genome: Vec<_> = (0..200).map(|_| self.pick(b"ACGT")).collect();
                let mut at = 0;
                while at < 190 {
                    let who = self.below(6);
                    for (i, text) in texts.iter_mut().enumerate() {
                        if who != i {
                            *text += &self.line(contig, at, &genome, faulty);
                        }
                    }
                    at += 1 + self.below(4);
                }
            }
            texts
        }
    }

    /// `options` are MIN_GQ, MIN_DP, IGNORE_FILTER_STATUS and OUTPUT_ALL_ROWS.
    fn command<'a>(
        files: &'a [String; 2],
        output: &'a str,
        options: (i32, i32, bool, bool),
        intervals: &'a [String],
    ) -> GenotypeConcordance<'a> {
        let (min_gq, min_dp, ignore_filter_status, output_all_rows) = options;
        GenotypeConcordance {
            truth_vcf: &files[0],
            call_vcf: &files[1],
            truth_sample: None,
            call_sample: None,
            output,
            output_vcf: true,
            intervals,
            intersect_intervals: true,
            min_gq,
            min_dp,
            output_all_rows,
            use_vcf_index: false,
            missing_sites_hom_ref: !intervals.is_empty(),
            ignore_filter_status,
            headers: Default::default(),
            snp_counter: Some(Counts::new()),
            indel_counter: Some(Counts::new()),
        }
    }

    fn decompressed(path: &str) -> String {
        let mut text = String::new();
        let mut file = BlockCompressedInputStream::fromFile(path).unwrap();
        file.read_to_string(&mut text).unwrap();
        text
    }

    struct Folder(PathBuf);
    impl Folder {
        fn new(name: &str) -> Self {
            let folder = std::env::temp_dir().join(format!("{name}-{}", std::process::id()));
            std::fs::create_dir(&folder).unwrap();
            Self(folder)
        }
        fn path(&self, name: &str) -> String {
            self.0.join(name).to_str().unwrap().to_owned()
        }
        fn write(&self, name: &str, text: &str) -> String {
            let path = self.path(name);
            std::fs::write(&path, text).unwrap();
            path
        }
    }
    impl Drop for Folder {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    /// The states, the output and the error. In the plain form the pair is classified again for the
    /// output, as in Java, and its alleles are normalized again.
    fn run(tool: &mut GenotypeConcordance<'_>, plain: bool) -> NativeResult<()> {
        let mut readers = [tool.truth_vcf, tool.call_vcf]
            .map(|path| VCFFileReader::withRequirement(Path::new(path), false).unwrap());
        let [truth, call] = &mut readers;
        let dictionary = truth.getFileHeader().getSequenceDictionary()?;
        let mut writer = tool
            .getVariantContextWriter(truth.getFileHeader(), call.getFileHeader(), &[])?
            .unwrap();
        let scheme = Factory::getScheme(tool.missing_sites_hom_ref);
        let [ts, cs] = ["truth0", "call0"];
        let result = (|| -> NativeResult<()> {
            let [left, right] = [rows(truth, None)?, rows(call, None)?];
            let mut pairs =
                PairedVariantSubContextIterator::new(left, ts, right, cs, dictionary.as_ref())?;
            while pairs.hasNext() {
                let pair = pairs.next()?;
                let [truth, call] =
                    [&pair.left_variant_context, &pair.right_variant_context].map(Option::as_ref);
                let classify = |tool: &GenotypeConcordance<'_>| {
                    let ignore = tool.ignore_filter_status;
                    let (gq, dp) = (tool.min_gq, tool.min_dp);
                    GenotypeConcordance::classify(truth, ts, call, cs, gq, dp, ignore)
                };
                let mut found = classify(tool)?;
                let counters = (tool.snp_counter.as_mut(), tool.indel_counter.as_mut());
                GenotypeConcordance::count_states(
                    truth,
                    call,
                    found.states,
                    counters.0,
                    counters.1,
                );
                if plain {
                    found = classify(tool)?;
                    found.output_alleles = None;
                }
                tool.writeVcfTuple(&pair, found, &mut writer, &scheme, ts, cs)?;
            }
            Ok(())
        })();
        writer.close()?;
        result
    }

    /// The VCF is a link to the last metrics file, which is written while the VCF is still open. The
    /// number of records is such that the last full block empties the buffer behind the compression.
    /// If this block waited for a thread, the content of the buffer would come after the metrics.
    #[test]
    fn a_vcf_that_is_a_metrics_file_too_has_the_bytes_of_a_single_thread() {
        let folder = Folder::new("linked");
        let mut random = Random(2);
        let mut head = "##fileformat=VCFv4.2\n##contig=<ID=c0,length=99999>\n".to_owned();
        head += "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"d\">\n";
        head += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
        let line = |i| {
            let bases: String = (0..150)
                .map(|_| random.pick(&['A', 'C', 'G', 'T']))
                .collect();
            format!("c0\t{i}\t.\tA\tA{bases}\t.\t.\t.\tGT\t0/1\n")
        };
        let lines: Vec<_> = (1..8000).map(line).collect();
        let names = |name: &str| {
            [
                GenotypeConcordance::OUTPUT_VCF_FILE_EXTENSION,
                GenotypeConcordance::CONTINGENCY_METRICS_FILE_EXTENSION,
            ]
            .map(|extension| folder.path(name) + extension)
        };
        let run = |name: &str, records: usize| {
            let files = ["truth0", "call0"].map(|sample| {
                let text = format!("{head}{sample}\n{}", lines[..records].concat());
                folder.write(sample, &text)
            });
            let output = folder.path(name);
            let mut tool = command(&files, &output, (0, 0, false, false), &[]);
            assert_eq!(tool.doWork().unwrap(), 0);
        };
        let [[vcf, metrics], [link, linked]] = ["plain", "linked"].map(names);
        run("plain", lines.len());
        // The end of the text of the last block that does not fit into the buffer any more
        let bytes = std::fs::read(&vcf).unwrap();
        let (mut at, mut buffered, mut length, mut end) = (0, 0, 0, 0);
        while at < bytes.len() {
            let size = 1 + usize::from(u16::from_le_bytes([bytes[at + 16], bytes[at + 17]]));
            at += size;
            length += u32::from_le_bytes(bytes[at - 4..at].try_into().unwrap()) as usize;
            buffered += size;
            if buffered > Defaults::BUFFER_SIZE as usize {
                (buffered, end) = (size, length);
            }
        }
        let text = decompressed(&vcf);
        let records = text[..end].lines().filter(|l| !l.starts_with('#')).count() + 1;
        assert!(end > 9 * 65_536 && records < lines.len(), "{end} {records}");
        std::os::unix::fs::symlink(&linked, link).unwrap();
        run("plain", records);
        run("linked", records);
        // Without a name, the stream does not use the pool.
        let expected = folder.path("expected");
        let file = File::create(&expected).unwrap();
        let file = BufWriter::with_capacity(Defaults::BUFFER_SIZE as usize, file);
        let mut stream = BlockCompressedOutputStream::new(file, None).unwrap();
        stream.write_all(decompressed(&vcf).as_bytes()).unwrap();
        std::fs::copy(metrics, &expected).unwrap();
        stream.close().unwrap();
        assert!(std::fs::read(linked).unwrap() == std::fs::read(expected).unwrap());
    }

    #[test]
    fn the_output_is_the_same_if_each_pair_is_classified_twice() {
        let folder = Folder::new("states");
        let mut random = Random(1);
        let (mut good, mut failed) = (0, 0);
        for round in 0..40 {
            let [truth, call] = random.pair(true);
            let files = [
                folder.write("truth.vcf", &truth),
                folder.write("call.vcf", &call),
            ];
            let options = (
                random.pick(&[0, 30]),
                random.pick(&[0, 10]),
                random.below(2) == 0,
                false,
            );
            let intervals = if random.below(2) == 0 {
                vec!["some".to_owned()]
            } else {
                vec![]
            };
            let [found, expected] = [false, true].map(|plain| {
                let output = folder.path("out");
                let mut tool = command(&files, &output, options, &intervals);
                let result = run(&mut tool, plain).map_err(|e| e.to_string());
                let counts = [&tool.snp_counter, &tool.indel_counter].map(|counts| {
                    let counts = counts.as_ref().unwrap();
                    let count = |t| CallState::ALL.map(|c| counts.getCount(t, c));
                    TruthState::ALL.map(count)
                });
                let path = output.clone() + GenotypeConcordance::OUTPUT_VCF_FILE_EXTENSION;
                (result, format!("{counts:?}"), decompressed(&path))
            });
            assert_eq!(found, expected, "round {round}, {options:?}, {intervals:?}");
            match found.0 {
                Ok(()) => good += 1,
                Err(_) => failed += 1,
            }
        }
        assert!(good > 10 && failed > 10, "{good} {failed}");
    }

    /// FNV-1a of the lines behind the header
    fn hash(text: &str) -> u64 {
        let lines = text
            .lines()
            .filter(|line| !line.starts_with("##") && !line.starts_with("# "));
        lines.fold(0xcbf2_9ce4_8422_2325, |hash, line| {
            line.bytes().chain(*b"\n").fold(hash, |hash, b| {
                (hash ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3)
            })
        })
    }

    #[test]
    fn the_files_are_those_of_picard() {
        let folder = Folder::new("concordance");
        let interval = "@HD\tVN:1.6\n@SQ\tSN:c0\tLN:200\n@SQ\tSN:c1\tLN:200\nc0\t20\t150\t+\ta\n";
        let intervals = [folder.write("a.interval_list", interval)];
        let options = [
            ((0, 0, false, false), &intervals[..0]),
            ((30, 0, false, true), &[]),
            ((0, 10, true, false), &[]),
            ((30, 10, true, true), &intervals),
            ((0, 0, false, false), &intervals),
        ];
        let found = std::array::from_fn(|i| {
            let mut random = Random(100 + i as u64);
            let [truth, call] = random.pair(false);
            let files = [("truth", &truth), ("call", &call)].map(|(name, text)| {
                let plain = folder.write(&format!("{i}.{name}.plain.vcf"), text);
                // Queries need an index.
                let indexed = folder.path(&format!("{i}.{name}.vcf"));
                VcfFormatConverter::new()
                    .doWork(&plain, &indexed, false)
                    .unwrap();
                indexed
            });
            let output = folder.path(&format!("{i}"));
            let (options, intervals) = options[i];
            command(&files, &output, options, intervals)
                .doWork()
                .unwrap();
            let read = |extension| std::fs::read_to_string(format!("{output}{extension}")).unwrap();
            [
                hash(&read(GenotypeConcordance::SUMMARY_METRICS_FILE_EXTENSION)),
                hash(&read(GenotypeConcordance::DETAILED_METRICS_FILE_EXTENSION)),
                hash(&read(
                    GenotypeConcordance::CONTINGENCY_METRICS_FILE_EXTENSION,
                )),
                hash(&decompressed(
                    &(output.clone() + GenotypeConcordance::OUTPUT_VCF_FILE_EXTENSION),
                )),
            ]
        });
        assert_eq!(found, RECORDED);
    }

    /// The hashes of the four files of Picard 3.5.0 for the same inputs and options
    const RECORDED: [[u64; 4]; 5] = [
        [
            0xd782_7d84_7d51_850e,
            0x56ae_7f44_a5d2_370b,
            0xed89_c556_9c75_6d7f,
            0x07d9_4662_af64_307a,
        ],
        [
            0x3e61_17db_6bc7_7488,
            0xf21b_ef4f_a7af_2dc4,
            0x9ad5_11e5_5e8e_3e09,
            0x70bb_e041_64d3_cbb4,
        ],
        [
            0x0b75_a7d7_d7b4_7bf6,
            0x4f02_c30e_420c_8044,
            0xb023_70ba_bd75_6a41,
            0x6934_6c9e_f656_c0a0,
        ],
        [
            0x8b82_cd65_2c12_b87c,
            0x222e_259b_9e34_f33a,
            0x93ca_74f8_8851_dbd6,
            0x9196_f038_0546_5257,
        ],
        [
            0x52a5_7c6f_623f_9580,
            0x1956_66f2_5486_e919,
            0x87fb_59a3_08d6_ffa2,
            0xd9c6_9774_eb37_69be,
        ],
    ];
}
