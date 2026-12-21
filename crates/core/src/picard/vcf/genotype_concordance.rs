//! Port of picard/vcf/GenotypeConcordance.java (owner T26).
use super::{
    by_interval_list_variant_context_iterator::ByIntervalListVariantContextIterator,
    genotype_concordance_contingency_metrics::GenotypeConcordanceContingencyMetrics as Contingency,
    genotype_concordance_counts::GenotypeConcordanceCounts as Counts,
    genotype_concordance_detail_metrics::GenotypeConcordanceDetailMetrics as Detail,
    genotype_concordance_scheme::GenotypeConcordanceScheme as Scheme,
    genotype_concordance_scheme_factory::GenotypeConcordanceSchemeFactory as Factory,
    genotype_concordance_state_codes::GenotypeConcordanceStateCodes as Code,
    genotype_concordance_states::{CALL_MAP, CallState, TRUTH_MAP, TruthAndCallStates, TruthState},
    genotype_concordance_summary_metrics::GenotypeConcordanceSummaryMetrics as Summary,
    paired_variant_sub_context_iterator::{PairedVariantSubContextIterator, VariantRows, VcfTuple},
    vcf_format_converter::{VariantOutput, open_variant_reader},
};
use crate::picard::{
    cmdline::command_line_program::{NativeResult, check_files, local_path},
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
            writer::{Options, VariantContextWriterBuilder},
        },
        vcf::{
            VCFFileReader, VCFHeader, VCFHeaderLineCount, VCFHeaderLineType, VCFInfoHeaderLine,
            VCFReader,
        },
    },
};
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

fn sample(header: &VCFHeader, provided: Option<&str>, role: &str) -> NativeResult<String> {
    if let Some(name) = provided {
        return Ok(name.to_owned());
    }
    if header.getNGenotypeSamples() > 1 {
        return Err(format!("picard.PicardException: {role}_SAMPLE is required when the {role}_VCF has more than one sample").into());
    }
    header.getGenotypeSamples().first().cloned().ok_or_else(|| {
        "java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0".into()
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
        Ok(Box::new(reader.iterator()?.map(|item| {
            item.map_err(|err| -> Box<dyn std::error::Error> {
                // A reader failure may wrap the VCF codec error with only the
                // position of the last successful record. Keep both diagnostics.
                if let Some(cause) = std::error::Error::source(&err) {
                    format!("{err}: {cause}").into()
                } else {
                    err.into()
                }
            })
        })))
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

    pub fn customCommandLineValidation(&mut self) -> NativeResult<()> {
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
        if errors.is_empty() {
            Ok(())
        } else {
            Err(errors.join("\n").into())
        }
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

    pub fn doWork(&mut self) -> NativeResult<i32> {
        self.customCommandLineValidation()?;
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
            check_files(&operands, Some(path))?;
        }
        let scheme = Factory::getScheme(self.missing_sites_hom_ref);
        let mut intervals: Option<IntervalList> = None;
        let mut interval_dictionary = None;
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
        let mut truth = open_variant_reader(&truth_path, self.use_vcf_index)?;
        let mut call = open_variant_reader(&call_path, self.use_vcf_index)?;
        let th = truth.getFileHeader();
        let ch = call.getFileHeader();
        let ts = sample(th, self.truth_sample, "TRUTH")?;
        let cs = sample(ch, self.call_sample, "CALL")?;
        for (header, file, name) in [(th, self.truth_vcf, &ts), (ch, self.call_vcf, &cs)] {
            if !header.getGenotypeSamples().contains(name) {
                return Err(format!("picard.PicardException: File {file} does not contain genotypes for sample {name}").into());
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
            while paired.hasNext() {
                let tuple = paired.next()?;
                Self::classifyVariantsWithCounters(
                    tuple.left_variant_context.as_ref(),
                    &ts,
                    tuple.right_variant_context.as_ref(),
                    &cs,
                    self.snp_counter.as_mut(),
                    self.indel_counter.as_mut(),
                    self.min_gq,
                    self.min_dp,
                    self.ignore_filter_status,
                )?;
                if let Some(out) = &mut writer {
                    self.writeVcfTuple(&tuple, out, &scheme, &ts, &cs)?;
                }
            }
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
        summary.writeFile(summary_path)?;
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
        detail.writeFile(detail_path)?;
        let mut contingency = self.metrics();
        for (kind, counts) in groups {
            let m = Contingency::fromCounts(kind, counts, &ts, &cs, self.missing_sites_hom_ref)?;
            contingency.addMetric(metric(
                "GenotypeConcordanceContingencyMetrics",
                Contingency::columns(),
                m.values(),
            ));
        }
        contingency.writeFile(contingency_path)?;
        call.close()?;
        truth.close()?;
        if let Some(out) = writer {
            out.close()?;
        }
        Ok(0)
    }

    fn getVariantContextWriter(
        &self,
        truth: &VCFHeader,
        call: &VCFHeader,
        inputs: &[&str],
    ) -> NativeResult<Option<VariantOutput>> {
        if !self.output_vcf {
            return Ok(None);
        }
        let path = format!("{}{}", self.output, Self::OUTPUT_VCF_FILE_EXTENSION);
        check_files(inputs, Some(&path))?;
        let mut builder = VariantContextWriterBuilder::new();
        builder
            .setOutputFile(&path)?
            .setReferenceDictionary(call.getSequenceDictionary()?)
            .setOption(Options::ALLOW_MISSING_FIELDS_IN_HEADER)
            .setOption(Options::INDEX_ON_THE_FLY);
        let mut out = VariantOutput::build(&mut builder, &path)?;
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
        // that index wins, including its optional assembly. Order by
        // the declared metadata fields, never per-process identities.
        let mut lines = VCFHeader::fromMetaData(lines).getMetaDataInInputOrder();
        let mut capacity = 16;
        while lines.len() > capacity / 4 * 3 {
            capacity *= 2;
        }
        lines[1..].sort_by_cached_key(|line| {
            let code = line.hashCode() as u32;
            (code ^ (code >> 16)) as usize & (capacity - 1)
        });
        out.writeHeader(&VCFHeader::fromMetaDataAndSamples(
            lines,
            vec![
                Self::OUTPUT_VCF_CALL_SAMPLE_NAME.into(),
                Self::OUTPUT_VCF_TRUTH_SAMPLE_NAME.into(),
            ],
        )?)?;
        Ok(Some(out))
    }

    fn writeVcfTuple(
        &self,
        tuple: &VcfTuple,
        writer: &mut VariantOutput,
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
        let alleles = Self::normalizeAlleles(truth, ts, call, cs, self.ignore_filter_status)?;
        if alleles.all_alleles.0.is_empty() {
            return Ok(());
        }
        let initial = call
            .or(truth)
            .ok_or("Both truth and call contexts are null!")?;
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
        let pair = Self::determineState(
            truth,
            ts,
            call,
            cs,
            self.min_gq,
            self.min_dp,
            self.ignore_filter_status,
        )?;
        let values = scheme
            .getConcordanceStateArray(pair.truth_state, pair.call_state)
            .ok_or("java.lang.NullPointerException: Missing scheme tuple")?;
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
        use VariantType::{INDEL, MIXED, NO_VARIATION, SNP};
        let a = truth.map_or(NO_VARIATION, VariantContext::getType);
        let b = call.map_or(NO_VARIATION, VariantContext::getType);
        let pair = Self::determineState(truth, ts, call, cs, min_gq, min_dp, ignore)?;
        let counter = match (a, b) {
            (SNP, SNP | MIXED | NO_VARIATION) | (MIXED | NO_VARIATION, SNP) => snp,
            (INDEL, INDEL | MIXED | NO_VARIATION) | (MIXED | NO_VARIATION, INDEL) => indel,
            _ => return Ok(false),
        };
        if let Some(counts) = counter {
            counts.increment(pair);
        }
        Ok(true)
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
            return Err("truthAllele2 should be null if truthAllele1 is null.".into());
        }
        if c1.is_none() && c2.is_some() {
            return Err("callAllele2 should be null if callAllele1 is null.".into());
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
                return Err(format!("java.lang.IllegalStateException: Genotype for Variant Context: {} does not have exactly 2 alleles",ctx.toString()?).into());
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
                    format!(
                        "java.lang.IllegalStateException: Ref alleles mismatch between: {} and {}",
                        truth.and_then(|v| v.toString().ok()).unwrap_or_default(),
                        call.and_then(|v| v.toString().ok()).unwrap_or_default()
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
        let gt = ctx
            .getGenotype(sample)?
            .ok_or("java.lang.NullPointerException: missing genotype")?;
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
        Ok(TruthAndCallStates::new(t, c))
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
