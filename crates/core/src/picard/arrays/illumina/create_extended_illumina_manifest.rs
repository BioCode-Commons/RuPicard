//! Port of `picard/arrays/illumina/CreateExtendedIlluminaManifest.java` (owner: T32B).

use super::{
    build37_extended_illumina_manifest::{EXTENDED, VERSION},
    build37_extended_illumina_manifest_record::Extended,
    build37_extended_illumina_manifest_record_creator::Creator,
    illumina_manifest::{Manifest, csv, npe},
    illumina_manifest_record::Assay,
    infinium_data_file::{self as data, Input},
    infinium_egt_file,
};
use crate::{
    helpers::{
        hts_records::field,
        hts_vcf::{file, unmapped},
        hts_vcf2::Progress,
    },
    picard::{
        cmdline::command_line_program::{Clp, Program},
        nio::picard_hts_path::PicardHtsPath,
        picard_exception::throwable,
        vcf::by_interval_list_variant_context_iterator::ByIntervalListVariantContextIterator,
    },
};
use ruhtsjdk::htsjdk::{
    samtools::{
        reference::ReferenceSequenceFileFactory,
        util::{Interval, IntervalList},
    },
    variant::utils::SAMSequenceDictionaryExtractor,
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{
    bytes,
    runtime::{self, Level},
};
use std::{
    collections::BTreeMap,
    fs::File,
    io::{BufWriter, Write},
};

const CLASS: &str = "picard.arrays.illumina.CreateExtendedIlluminaManifest";
#[derive(Default)]
pub struct CreateExtendedIlluminaManifest;
struct Options {
    input: JavaString,
    output: JavaString,
    report: JavaString,
    reference: JavaString,
    bad: Option<JavaString>,
    cluster: Option<JavaString>,
    db: Option<JavaString>,
    duplicates: bool,
}
fn options<T: Transport>(clp: &mut Clp<'_, T>) -> Result<Options, Fault> {
    let mut optional = |key| match field(clp, CLASS, key)? {
        Value::File(s) => Ok(Some(s)),
        Value::Null => Ok(None),
        v => Err(unmapped(format!("{v:?}"))),
    };
    Ok(Options {
        bad: optional("BAD_ASSAYS_FILE")?,
        cluster: optional("CLUSTER_FILE")?,
        db: optional("DBSNP_FILE")?,
        input: file(clp, CLASS, "INPUT")?,
        output: file(clp, CLASS, "OUTPUT")?,
        report: file(clp, CLASS, "REPORT_FILE")?,
        reference: clp
            .reference_sequence
            .clone()
            .ok_or_else(|| unmapped("reference"))?,
        duplicates: field(clp, CLASS, "FLAG_DUPLICATES")? == Value::Bool(true),
    })
}

impl<T: Transport> Program<T> for CreateExtendedIlluminaManifest {
    fn reference_hts_path(&mut self, clp: &mut Clp<'_, T>) -> Result<Option<PicardHtsPath>, Fault> {
        clp.file_reference_hts_path(
            "picard.arrays.illumina.CreateExtendedIlluminaManifest$1",
            "REFERENCE_SEQUENCE",
        )
    }
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        let o = options(clp)?;
        for path in [
            Some(&o.input),
            o.cluster.as_ref(),
            o.db.as_ref(),
            Some(&o.reference),
        ]
        .into_iter()
        .flatten()
        {
            bytes::assert_file_is_readable(clp.ch, path)?;
        }
        // Routing requires build 37 without additional liftover inputs.
        Ok((o.duplicates && o.cluster.is_none()).then(|| {
            vec![Some(JavaString::of(
                "In order to flag duplicates, a CLUSTER_FILE must be supplied",
            ))]
        }))
    }
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let o = options(clp)?;
        match run(clp.ch, &o) {
            Err(Fault::Thrown(t)) if runtime::token_instanceof(clp.ch, t.id, data::IO)? => {
                Err(throwable(clp.ch, data::PICARD, t.message(), Some(&t)))
            }
            result => result,
        }
    }
}
fn info<T: Transport>(ch: &mut Channel<T>, text: &str) -> Result<(), Fault> {
    runtime::log(ch, CLASS, Level::Info, None, &[Value::str(text)])
}
fn absolute<T: Transport>(ch: &mut Channel<T>, path: &JavaString) -> Result<String, Fault> {
    Ok(runtime::file_absolute_path(ch, path)?.to_string_lossy())
}
fn create<T: Transport>(ch: &mut Channel<T>, path: &JavaString) -> Result<BufWriter<File>, Fault> {
    File::create(path.to_string_lossy())
        .map(BufWriter::new)
        .map_err(|_| bytes::stream_open_error(ch, path, true))
}
fn run<T: Transport>(ch: &mut Channel<T>, o: &Options) -> Result<i32, Fault> {
    let path = o.reference.to_string_lossy();
    let dict = SAMSequenceDictionaryExtractor::extractDictionary(&path)
        .map_err(|e| crate::helpers::hts_intervals::input_error(ch, e))?
        .ok_or_else(|| unmapped("missing reference dictionary"))?;
    let mut progress = Progress::new(ch, CLASS, 10_000, "Processed")?;
    let mut reference =
        ReferenceSequenceFileFactory::getReferenceSequenceFile(path).map_err(unmapped)?;
    let mut m = Manifest::open(ch, &o.input, false)?;
    bytes::assert_file_is_writable(ch, &o.output)?;
    if let Some(bad) = &o.bad {
        bytes::assert_file_is_writable(ch, bad)?;
    }
    bytes::assert_file_is_writable(ch, &o.report)?;
    let mut sites = [
        IntervalList::withDictionary(dict.clone()),
        IntervalList::withDictionary(dict),
    ];
    let mut creator = Creator::default();
    info(
        ch,
        "Phase 1.  First Pass through the manifest.  Build coordinate map for dupe flagging and make SNP and indel-specific interval lists for parsing dbSnp",
    )?;
    let mut records = Vec::new();
    // Manifest.iterator has another level of lookahead above the CSV parser.
    let mut next = Some(
        m.parser
            .next_fields()
            .map_err(|e| crate::picard::picard_exception::parser_fault(ch, e))?,
    );
    while (records.len() as i32) < m.loci {
        let Some(row) = next.take() else { break };
        if row.len() != m.columns.len()
            || row[0]
                .as_deref()
                .ok_or_else(|| {
                    npe(
                        ch,
                        "Cannot invoke \"String.startsWith(String)\" because \"line[0]\" is null",
                    )
                })?
                .starts_with('[')
        {
            break;
        }
        progress.advance(ch, 1, "0", 0)?;
        if m.parser
            .has_next()
            .map_err(|e| crate::picard::picard_exception::parser_fault(ch, e))?
        {
            next = Some(
                m.parser
                    .next_fields()
                    .map_err(|e| crate::picard::picard_exception::parser_fault(ch, e))?,
            );
        }
        let a = Assay::parse(ch, &m.columns, row)?;
        let r = creator.create(ch, a, reference.as_mut())?;
        if !r.failed() {
            let p = r.pos.ok_or_else(|| unmapped("position"))?;
            let length = r.a.len().max(r.b.len()) as i32;
            sites[usize::from(r.assay.indel())]
                .add(Interval::new(r.chrom.as_str(), p, p.wrapping_add(length)))
                .map_err(unmapped)?;
        }
        records.push(r);
    }
    for list in &mut sites {
        list.sort();
    }
    info(
        ch,
        "Phase 2.  Parse dbSnpVCF and build SNP and indel-specific locus to rsId maps",
    )?;
    let mut rs = [BTreeMap::new(), BTreeMap::new()];
    if let Some(db) = &o.db {
        for (i, msg) in ["SNP-specific", "indel-specific"].into_iter().enumerate() {
            info(ch, msg)?;
            let mut progress = Progress::new(ch, CLASS, 10_000, "Processed")?;
            let read_error =
                |ch: &mut Channel<T>, error: Box<dyn std::error::Error>| match error
                    .downcast::<std::io::Error>()
                {
                    Ok(e) => crate::helpers::hts_vcf::read_error(ch, db, *e),
                    Err(e) => unmapped(e),
                };
            let mut reader =
                ruhtsjdk::htsjdk::variant::vcf::VCFFileReader::new(db.to_string_lossy())
                    .map_err(|e| read_error(ch, e.into()))?;
            let mut rows = ByIntervalListVariantContextIterator::new(&mut reader, &sites[i])
                .map_err(|e| read_error(ch, e))?;
            while rows.hasNext() {
                let vc = rows.next().map_err(|e| read_error(ch, e))?;
                progress.advance(ch, 1, vc.getContig(), vc.getStart())?;
                for p in vc.getStart()..=vc.getEnd() {
                    rs[i].insert((vc.getContig().to_owned(), p), vc.getID().to_owned());
                }
            }
        }
    }
    if o.duplicates {
        info(ch, "Loading the egt file for duplicate resolution")?;
        let path = o.cluster.as_ref().ok_or_else(|| unmapped("cluster"))?;
        let result = data::read(ch, path)
            .and_then(|v| infinium_egt_file::parse(Input(&v)).map_err(|e| e.fault(ch)));
        let egt = data::wrap_io(ch, path, "reading cluster", result)?;
        duplicates(ch, &mut records, &egt)?;
    }
    let mut out = create(ch, &o.output)?;
    let (last, header) = m
        .header
        .split_last()
        .ok_or_else(|| unmapped("empty header"))?;
    let width = last.len();
    for row in header {
        writeln!(out, "{}", csv(row)).map_err(unmapped)?;
    }
    let mut add = |key: &str, value: String| {
        writeln!(out, "{key},{value}{}", ",".repeat(width.saturating_sub(2))).map_err(unmapped)
    };
    add(VERSION, "2.0".into())?;
    add("Target Build", "37".into())?;
    add("Target Reference File", absolute(ch, &o.reference)?)?;
    if let Some(path) = &o.cluster {
        add("Cluster File", absolute(ch, path)?)?;
    }
    if let Some(path) = &o.db {
        add("dbSNP File", absolute(ch, path)?)?;
    }
    writeln!(
        out,
        "{}\n[Assay]{}\n{},{}",
        csv(last),
        ",".repeat(width - 1),
        m.columns.join(","),
        EXTENDED.join(",")
    )
    .map_err(unmapped)?;
    info(ch, "Phase 3.  Generate the Extended Illumina Manifest")?;
    let mut progress = Progress::new(ch, CLASS, 10_000, "Processed")?;
    for batch in records.chunks_mut(512) {
        let positions: Vec<_> = batch
            .iter()
            .map(|r| f64::from(r.pos.unwrap_or_default()))
            .collect();
        let formatted = runtime::decimal_batch(ch, "0", &positions)?;
        for (r, pos) in batch.iter_mut().zip(formatted) {
            progress.advance(ch, 1, "0", 0)?;
            let a = &r.assay;
            r.rs = rs[usize::from(a.indel())]
                .get(&(a.chrom.clone(), a.pos))
                .cloned();
            writeln!(
                out,
                "{},{},{},{},{},{},{},{}",
                csv(&a.row),
                r.chrom,
                r.pos
                    .map_or_else(|| "null".into(), |_| pos.to_string_lossy()),
                r.reference,
                r.a,
                r.b,
                r.rs.as_deref().unwrap_or("null"),
                r.flag
            )
            .map_err(unmapped)?;
        }
    }
    out.flush().map_err(unmapped)?;
    drop(out);
    if let Some(path) = &o.bad {
        let mut bad = create(ch, path)?;
        writeln!(bad,"## The following assays were marked by CreateExtendedIlluminaManifest as Unparseable (input file: {})\n#IlmnId,Name,GenomeBuild,Chr,MapInfo,FailureFlag",absolute(ch,&o.input)?).map_err(unmapped)?;
        for batch in records.chunks(512) {
            let positions: Vec<_> = batch
                .iter()
                .filter(|r| r.failed())
                .map(|r| f64::from(r.assay.pos))
                .collect();
            if positions.is_empty() {
                continue;
            }
            let formatted = runtime::decimal_batch(ch, "0", &positions)?;
            for (r, pos) in batch.iter().filter(|r| r.failed()).zip(formatted) {
                let a = &r.assay;
                writeln!(
                    bad,
                    "{},{},{},{},{},{}",
                    a.id,
                    a.name,
                    a.build,
                    a.chrom,
                    pos.to_string_lossy(),
                    r.flag
                )
                .map_err(unmapped)?;
            }
        }
        bad.flush().map_err(unmapped)?;
    }
    report(ch, o, &records, &creator)?;
    Ok(0)
}

fn duplicates<T: Transport>(
    ch: &mut Channel<T>,
    records: &mut [Extended],
    egt: &infinium_egt_file::Egt,
) -> Result<(), Fault> {
    use rupicard_spi::functions::{self, Container, History, Key, Order, Step};

    // The coordinate map has one put per distinct key. Preserve that history
    // for the stream collecting duplicate groups into its second map.
    let caps = crate::helpers::hts_wgs::caps(ch)?;
    let mut index = BTreeMap::new();
    let mut groups = Vec::new();
    let mut steps = Vec::new();
    for (chunk, batch) in records.chunks(4096).enumerate() {
        let positions: Vec<_> = batch
            .iter()
            .map(|r| f64::from(r.pos.unwrap_or_default()))
            .collect();
        let formatted = runtime::decimal_batch(ch, "0", &positions)?;
        for (i, (r, pos)) in batch.iter().zip(formatted).enumerate() {
            if r.failed() {
                continue;
            }
            let mut key = format!("{}:{pos}.{}", r.chrom, r.reference);
            if r.a != r.reference {
                key.push('.');
                key.push_str(&r.a);
            }
            if r.b != r.a && r.b != r.reference {
                key.push('.');
                key.push_str(&r.b);
            }
            let group = *index.entry(key).or_insert_with_key(|s| {
                let id = groups.len();
                steps.push(Step::Put(Key::Value(Value::str(s))));
                groups.push(Vec::new());
                id
            });
            groups[group].push(chunk * 4096 + i);
        }
    }
    drop(index);
    let mut map = Order::new(Container::HashMap(None));
    let order = map.after(ch, &caps, &steps)?;
    map.release(ch)?;
    let mut history = History::new();
    let mut keys = Vec::new();
    let mut duplicates = Vec::new();
    for id in order {
        let id = id as usize;
        if groups[id].len() > 1 {
            let Step::Put(key) = &steps[id] else {
                return Err(unmapped("unexpected coordinate map removal"));
            };
            keys.push(history.key(key.clone()));
            duplicates.push(&groups[id]);
        }
    }
    let collected = history.to_map(&keys);
    history.ask(collected);
    for &id in &functions::orders(ch, &caps, &[history])?[0][0] {
        let group = duplicates[id as usize];
        let mut best = None;
        for &i in group {
            let idx=egt.names.get(&records[i].assay.name).ok_or_else(||npe(ch,"Cannot invoke \"java.lang.Float.floatValue()\" because the return value of \"java.util.Map.get(Object)\" is null"))?;
            let score = egt.clusters[*idx].score;
            if best.is_none_or(|(_, s): (_, f32)| {
                !s.is_nan() && (score.is_nan() || score.total_cmp(&s).is_gt())
            }) {
                best = Some((i, score));
            }
        }
        for &i in group {
            if Some(i) != best.map(|p| p.0) {
                records[i].flag = "DUPE".into();
            }
        }
    }
    Ok(())
}

fn report<T: Transport>(
    ch: &mut Channel<T>,
    o: &Options,
    records: &[Extended],
    creator: &Creator,
) -> Result<(), Fault> {
    let mut s = format!(
        "CreateExtendedIlluminaManifest (version: 2.0) Report For: {}\nGenerated on: {}\nUsing Illumina Manifest: {}\n",
        bytes::file_name(ch, &o.output)?.to_string_lossy(),
        runtime::now(ch)?.1.to_string_lossy(),
        absolute(ch, &o.input)?
    );
    if o.duplicates {
        s.push_str("Duplicates were flagged\n");
    }
    if let Some(path) = &o.cluster {
        s.push_str(&format!("Using Illumina EGT: {}\n", absolute(ch, path)?));
    }
    s.push('\n');
    if creator.inferred || !creator.unsupported.is_empty() {
        s.push_str("NOTES / Warnings:\n");
        if creator.inferred {
            s.push_str("REF_STRAND was NOT defined in the manifest.  We have inferred it from sequence / strand information in the manifest.\n");
        }
        if !creator.unsupported.is_empty() {
            s.push_str("Records were found within the manifest on Genome Builds for which you have not provided liftover information.\n They have been failed with the flag: UNSUPPORTED_GENOME_BUILD\n The following unexpected Genome Builds were found: ");
            s.push_str(
                &creator
                    .unsupported
                    .iter()
                    .cloned()
                    .collect::<Vec<_>>()
                    .join(", "),
            );
            s.push('\n');
        }
        s.push('\n');
    }
    let mut out = create(ch, &o.report)?;
    out.write_all(s.as_bytes()).map_err(unmapped)?;
    let mut builds = BTreeMap::new();
    let mut counts = BTreeMap::new();
    let mut total = [0; 2];
    let mut failed = [0; 2];
    let mut ambiguous = [0; 2];
    for r in records {
        let a = &r.assay;
        let i = usize::from(a.indel());
        total[i] += 1;
        failed[i] += i32::from(r.failed());
        *builds.entry(a.major()).or_insert(0) += 1;
        *counts.entry((i, r.flag.as_str())).or_insert(0) += 1;
        if !r.failed() && a.ambiguous() && matches!(a.reference.as_str(), "+" | "-") {
            ambiguous[usize::from(a.reference == "-")] += 1;
        }
    }
    let count = |i, flag| counts.get(&(i, flag)).copied().unwrap_or(0);
    let unsupported = count(0, "UNSUPPORTED_GENOME_BUILD") + count(1, "UNSUPPORTED_GENOME_BUILD");
    let n = records.len() as i32;
    let mut pattern = String::new();
    let mut args = Vec::new();
    let mut line = |name: &str, num: i32| {
        pattern.push_str("%s: %d%n");
        args.extend([Value::str(name), Value::Int(num)]);
    };
    line("Total Number of Assays", n);
    line(
        "Number of Assays on Build 37",
        builds.remove("37").unwrap_or(0),
    );
    for (build, num) in builds {
        line(&format!("Number of Assays on Build {build}"), num);
    }
    line("Number of Assays on unsupported genome build", unsupported);
    line("Number of Assays failing liftover", 0);
    line(
        "\nNumber of Assays on Build 37 or successfully lifted over",
        n - unsupported,
    );
    line("Number of Passing Assays", n - failed[0] - failed[1]);
    line(
        "Number of Duplicated Assays",
        count(0, "DUPE") + count(1, "DUPE"),
    );
    line("Number of Failing Assays", failed[0] + failed[1]);
    for (i, kind) in ["SNPs", "Indels"].into_iter().enumerate() {
        line(&format!("\nNumber of {kind}"), total[i]);
        line(&format!("Number of Passing {kind}"), total[i] - failed[i]);
        line(&format!("Number of Duplicated {kind}"), count(i, "DUPE"));
        line(&format!("\nNumber of Failing {kind}"), failed[i]);
        line(
            &format!("Number of {kind} failed by Illumina"),
            count(i, "ILLUMINA_FLAGGED"),
        );
        if i == 0 {
            line("Number of SNPs failed for refStrand mismatch", 0);
            line(
                "Number of SNPs failed for missing AlleleB ProbeSeq",
                count(i, "MISSING_ALLELE_B_PROBESEQ"),
            );
            line(
                "Number of SNPs failed for alleleA probe sequence mismatch",
                count(i, "PROBE_SEQUENCE_MISMATCH"),
            );
            line("Number of ambiguous SNPs on Positive Strand", ambiguous[0]);
            line("Number of ambiguous SNPs on Negative Strand", ambiguous[1]);
        } else {
            line(
                "Number of Indels failed for probe sequence mismatch",
                count(i, "PROBE_SEQUENCE_MISMATCH"),
            );
            line(
                "Number of Indels failed for source sequence invalid",
                count(i, "SOURCE_SEQUENCE_INVALID"),
            );
            line("Number of Indels not found", count(i, "INDEL_NOT_FOUND"));
            line(
                "Number of Indels failed for conflict",
                count(i, "INDEL_CONFLICT"),
            );
        }
    }
    out.write_all(
        runtime::format(ch, &pattern, &args)?
            .to_string_lossy()
            .as_bytes(),
    )
    .map_err(unmapped)?;
    out.flush().map_err(unmapped)
}
