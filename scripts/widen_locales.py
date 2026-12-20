#!/usr/bin/env python3
"""Update only the environment predicates of implemented native rules (CMD-38).

Run again after merging new tables. --check never writes. Unknown commands
get the time-zone change only until their text sinks have been reviewed.
"""
import argparse
import json
from pathlib import Path
import re
import sys
import tomllib

ROOT = Path(__file__).resolve().parents[1]

# These commands have binary, explicitly coded or numeric-only I/O, or
# leave charset-sensitive operations to Java. Never infer this from a name.
# The run-folder preflight checks ASCII names, sheet labels, assignments
# and XML. Converter names are restricted by their argument tables. The
# variant-metrics preflight checks all input text, including sample aliases.
C_OK = set("""
CalculateReadGroupChecksum CheckTerminatorBlock BamIndexStats BuildBamIndex
MeanQualityByCycle QualityScoreDistribution CollectQualityYieldMetrics
CollectBaseDistributionByCycle CollectQualityYieldMetricsFlow
AccumulateQualityYieldMetrics CollectUmiPrevalenceMetrics
ExtractIlluminaBarcodes CollectIlluminaBasecallingMetrics CollectHiSeqXPfFailMetrics
IlluminaBasecallsToSam IlluminaBasecallsToFastq CollectIlluminaLaneMetrics
CheckIlluminaDirectory AccumulateVariantCallingMetrics
""".split())
# CMD-49. BAMFileReader.readHeader calls BufferedLineReader.fromString,
# which uses the default charset for String.getBytes(). Even an ASCII
# command line can give different headers, log text or records under C.
BAM_HEADER_UTF8 = set("""
AddCommentsToBam AddOrReplaceReadGroups CleanSam DownsampleSam FixMateInformation
GatherBamFiles MarkIlluminaAdapters MergeSamFiles PositionBasedDownsampleSam ReorderSam
ReplaceSamHeader RevertOriginalBaseQualitiesAndAddMateCigar SamFormatConverter SortSam
SplitSamByNumberOfReads ViewSam
""".split())
# The quality collector calls getBytes() on the qa/qc/qg/qt tag values.
REMOVED_FROM_C = BAM_HEADER_UTF8 | {"CollectQualityYieldMetricsSNVQ"}
# The seven CMD-46 VCF readers and RenameSampleInVcf below depend on the default input charset
# in stock, including sample validation before GatherVcfs copies blocks.
UTF8_ONLY = REMOVED_FROM_C | set("""
SortVcf MergeVcfs GatherVcfs SplitVcfs MakeSitesOnlyVcf VcfFormatConverter FilterVcf
RenameSampleInVcf
VcfToIntervalList UpdateVcfSequenceDictionary MakeVcfSampleNameMap
SamToFastq FastqToSam SamToFastqWithTags CollectAlignmentSummaryMetrics CollectInsertSizeMetrics
CreateVerifyIDIntensityContaminationMetricsFile MarkDuplicates CollectHsMetrics CollectTargetedPcrMetrics
CollectWgsMetrics CollectRawWgsMetrics CollectWgsMetricsWithNonZeroCoverage CollectDuplicateMetrics
CreateBafRegressMetricsFile SetNmMdAndUqTags SetNmAndUqTags CompareMetrics SplitSamByLibrary
IntervalListToBed BedToIntervalList NonNFastaSize NormalizeFasta ExtractSequences ScatterIntervalsByNs
LiftOverIntervalList FindMendelianViolations CollectVariantCallingMetrics GenotypeConcordance
LiftoverVcf SortGff CollectJumpingLibraryMetrics CollectOxoGMetrics CollectGcBiasMetrics
CollectRrbsMetrics LiftOverHaplotypeMap CheckFingerprint ConvertHaplotypeDatabaseToVcf
CheckDuplicateMarking SimpleMarkDuplicatesWithMateCigar MarkDuplicatesWithMateCigar
UmiAwareMarkDuplicatesWithMateCigar CollectIndependentReplicateMetrics EstimateLibraryComplexity
BpmToNormalizationManifestCsv VcfToAdpc MergePedIntoVcf CombineGenotypingArrayVcfs
CollectArraysVariantCallingMetrics CreateSequenceDictionary IntervalListTools FilterSamReads RevertSam
ConvertSequencingArtifactToOxoG CollectSequencingArtifactMetrics CollectMultipleMetrics MergeBamAlignment
BaitDesigner CollectSamErrorMetrics CompareSAMs CreateExtendedIlluminaManifest GtcToVcf
""".split())
LOCALES = [lang + "." + suffix for lang in ("C", "en_US", "de_DE", "ja_JP", "tr_TR")
           for suffix in ("UTF-8", "utf8")]
PROPS = {"user.language": ["de", "ja", "tr", "en"], "user.country": ["DE", "JP", "TR", "US"]}
ENV = {"locale", "locale_mixed", "timezone", "timezone_any", "timezone_unset", "properties"}


def rewrite(text, tool):
    old = tomllib.loads(text)
    if old["tool"] != tool or not old["rule"]:
        raise ValueError(f"{tool}: missing rules or wrong tool")
    parts = re.split(r"(?m)(?=^\[\[rule\]\]\s*$)", text)
    reviewed = tool in C_OK | UTF8_ONLY
    properties_for_tool = PROPS
    locales = LOCALES + (["C", "POSIX"] if tool in C_OK else [])
    # IlluminaManifestRecord uses default-locale String.toUpperCase().
    # Under Turkish a lower-case [d/i] fails with an illegal allele in
    # stock, while the ASCII parser takes the indel branch.
    if tool == "CreateExtendedIlluminaManifest":
        locales = [v for v in locales if not v.startswith("tr_TR.")]
        properties_for_tool = {**PROPS, "user.language": ["de", "ja", "en"]}
    if not reviewed:
        print(f"{tool}: review locale/charset before admitting new locales", file=sys.stderr)
    for i, rule in enumerate(old["rule"], 1):
        # Refuse unrecognised edits instead of silently losing a predicate.
        if rule["state"] != "implemented":
            raise ValueError(f"{tool}: review existing approval for {rule['id']}")
        block = parts[i]
        if not set(rule.get("timezone", [])) <= {"UTC", "America/New_York"}:
            raise ValueError(f"{tool}: unreviewed TZ list")
        block = re.sub(r"(?m)^timezone(?:_unset|_any)?\s*=.*\n", "", block)
        settings = "timezone_any = true\ntimezone_unset = true\n"
        if reviewed:
            # Accept the former C/POSIX entries only for reviewed removals.
            previous = LOCALES + (["C", "POSIX"] if tool in C_OK | REMOVED_FROM_C else [])
            if not set(rule["locale"]) <= set(previous):
                raise ValueError(f"{tool}: unreviewed locale list")
            props = rule.get("properties", {})
            if any(k not in PROPS or not set(v) <= set(PROPS[k]) for k, v in props.items()):
                raise ValueError(f"{tool}: unreviewed properties")
            block = re.sub(r"(?m)^locale_mixed\s*=.*\n", "", block)
            block = re.sub(r"(?m)^locale\s*=.*$", "locale = " + json.dumps(locales), block)
            settings = "locale_mixed = true\n" + settings
            block = re.sub(r'(?m)^\[rule.properties\]\n(?:"user\.(?:language|country)" = .*\n)*', "", block)
            insert = re.search(r"(?m)^\[rule\.", block)
            at = insert.start() if insert else len(block.rstrip())
            properties = "[rule.properties]\n" + "".join(
                f'"{key}" = {json.dumps(vals)}\n' for key, vals in properties_for_tool.items())
            block = block[:at].rstrip() + "\n" + properties + block[at:].lstrip("\n")
        parts[i], n = re.subn(r"(?m)^locale\s*=.*\n", lambda m: m[0] + settings, block)
        if n != 1:
            raise ValueError(f"{tool}: expected one locale per rule")
    result = "".join(parts)
    new = tomllib.loads(result)
    for r in new["rule"]:
        if not r["timezone_any"] or not r["timezone_unset"] or "timezone" in r:
            raise ValueError(f"{tool}: timezone rewrite failed")
        if reviewed and (r["locale"] != locales or not r["locale_mixed"] or r["properties"] != properties_for_tool):
            raise ValueError(f"{tool}: locale rewrite failed")
    for doc in (old, new):
        for r in doc["rule"]:
            for key in ENV if reviewed else {"timezone", "timezone_any", "timezone_unset"}:
                r.pop(key, None)
    if old != new:
        raise ValueError(f"{tool}: unrelated changes")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    changes = {}
    names = [row.split()[1] for row in (ROOT / "layout/native.tsv").read_text().splitlines()
             if row.startswith("native\t")]
    count = 0
    for tool in names:
        path = ROOT / "routing" / (tool + ".toml")
        original = path.read_text()
        result = rewrite(original, tool)
        if result != rewrite(result, tool):
            raise ValueError(f"{tool}: second rewrite would change the table")
        count += len(tomllib.loads(result)["rule"])
        if original != result:
            changes[path] = result
    print(f"{len(names)} native tables, {count} rules, {len(changes)} need updating")
    if args.check:
        for path in changes:
            print(path)
        return int(bool(changes))
    for path, result in changes.items():
        path.write_text(result)
    return 0


if __name__ == "__main__":
    sys.exit(main())
