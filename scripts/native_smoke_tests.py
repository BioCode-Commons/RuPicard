#!/usr/bin/env python3
"""Small native regressions; no JDK, JAR, Java oracle or executable PATH is used."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile
import time


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def record_fields(line):
    fields = line.split('\t')
    return tuple(fields[:11]), tuple(sorted(fields[11:]))


def records(path):
    return [record_fields(line) for line in path.read_text().splitlines() if not line.startswith('@')]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bin-dir', type=Path, required=True)
    parser.add_argument('--evidence-dir', type=Path)
    args = parser.parse_args()
    bindir = args.bin_dir.resolve(strict=True)
    if args.evidence_dir:
        evidence = args.evidence_dir.resolve()
        evidence.mkdir(parents=True, exist_ok=False)
    else:
        evidence = Path(tempfile.mkdtemp(prefix='rupicard-native-smoke-'))
    empty_path = evidence/'empty-path'
    empty_path.mkdir()
    env = dict(os.environ)
    env['PATH'] = str(empty_path)
    for key in ('JAVA_HOME', 'JDK_HOME', 'JRE_HOME', 'CLASSPATH',
                'JAVA_TOOL_OPTIONS', '_JAVA_OPTIONS', 'JDK_JAVA_OPTIONS',
                'RUGATK_LAUNCHER_JVM_OPTIONS', 'RUPICARD_BACKEND'):
        env.pop(key, None)
    env['TMPDIR'] = str(evidence)
    sequence = 'ACGT'*20
    reference = evidence/'reference.fa'
    reference.write_text('>chr1\n'+sequence+'\n')
    (evidence/'reference.fa.fai').write_text('chr1\t80\t6\t80\t81\n')
    (evidence/'reference.dict').write_text('@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:80\tM5:'+hashlib.md5(sequence.encode()).hexdigest()+'\n')
    targets = evidence/'targets.interval_list'
    targets.write_text('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:80\nchr1\t20\t39\t+\ttarget\n')
    sam = evidence/'input.sam'
    header = '@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:80\n@RG\tID:rg1\tSM:sample1\tPL:ILLUMINA\n'
    bodies = [
        'later\t0\tchr1\t21\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:rg1\tNM:i:0',
        'earlier\t0\tchr1\t5\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:rg1\tNM:i:0',
        'unmapped\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\tRG:Z:rg1',
    ]
    sam.write_text(header+'\n'.join(bodies)+'\n')
    results = []
    binaries = {}
    registries = {}

    def run(name, binary, arguments, expected=0, validate=None):
        start = time.monotonic()
        row = dict(name=name, argv=[str(binary)]+arguments, expected_exit=expected,
                   native_binary_sha256=binaries[binary.name])
        try:
            proc = subprocess.run(row['argv'], env=env, cwd=evidence,
                                  capture_output=True, timeout=60)
            row.update(exit_code=proc.returncode,
                       stdout_file=name+'.stdout', stderr_file=name+'.stderr')
            (evidence/row['stdout_file']).write_bytes(proc.stdout)
            (evidence/row['stderr_file']).write_bytes(proc.stderr)
            if proc.returncode != expected:
                raise AssertionError('exit %s, expected %s' % (proc.returncode, expected))
            if validate:
                validate(proc)
            row['status'] = 'PASS'
        except Exception as error:
            row.update(status='FAIL', error=str(error))
        row['elapsed_seconds'] = round(time.monotonic()-start, 6)
        results.append(row)

    for name in ('rupicard', 'rupicard-native'):
        binary = (bindir/name).resolve(strict=True)
        # Key by the resolved executable name; both are separate Cargo binaries.
        binaries[binary.name] = sha256(binary)
        prefix = name
        def check_registry(proc, key=name):
            entries = dict(line.split('\t') for line in proc.stdout.decode().splitlines())
            assert len(entries) == 121, 'registry must retain all 121 upstream names'
            assert sum(v == 'native' for v in entries.values()) == 121
            assert entries.get('BaitDesigner') == 'native'
            registries[key] = entries
        run(prefix+'-registry', binary, ['--list-tools'], validate=check_registry)
        design = evidence/(name+'-design')
        def check_bait(proc, directory=design):
            fasta = (directory/'smoke.design.fasta').read_text().splitlines()
            assert len(fasta) == 2 and fasta[0] == '>target_bait#1'
            assert fasta[1] == sequence[19:39], 'bait sequence must equal its reference slice'
            intervals = [line for line in (directory/'smoke.baits.interval_list').read_text().splitlines() if not line.startswith('@')]
            assert intervals == ['chr1\t20\t39\t+\ttarget_bait#1']
        run(prefix+'-bait-designer', binary, ['BaitDesigner', 'TARGETS='+str(targets),
            'R='+str(reference), 'DESIGN_NAME=smoke', 'OUTPUT_DIRECTORY='+str(design),
            'DESIGN_STRATEGY=CenteredConstrained', 'BAIT_SIZE=20', 'BAIT_OFFSET=13',
            'LEFT_PRIMER=null', 'RIGHT_PRIMER=null', 'POOL_SIZE=0'], validate=check_bait)
        dictionary = evidence/(name+'.dict')
        def check_dictionary(proc, path=dictionary):
            lines = [s for s in path.read_text().splitlines() if s.startswith('@SQ\t')]
            assert len(lines) == 1
            fields = dict(f.split(':', 1) for f in lines[0].split('\t')[1:])
            assert fields['SN'] == 'chr1' and fields['LN'] == '80'
            assert fields['M5'] == hashlib.md5(sequence.encode()).hexdigest()
        run(prefix+'-dictionary', binary, ['CreateSequenceDictionary',
            'R='+str(reference), 'O='+str(dictionary)], validate=check_dictionary)
        sorted_sam = evidence/(name+'.sorted.sam')
        def check_sort(proc, path=sorted_sam):
            assert records(path) == [record_fields(bodies[i]) for i in (1, 0, 2)], 'sorted records changed'
            assert 'SO:coordinate' in path.read_text().splitlines()[0]
        run(prefix+'-sort', binary, ['SortSam', 'I='+str(sam),
            'O='+str(sorted_sam), 'SORT_ORDER=coordinate'], validate=check_sort)
        bam = evidence/(name+'.bam')
        run(prefix+'-sam-to-bam', binary, ['SamFormatConverter',
            'I='+str(sam), 'O='+str(bam)],
            validate=lambda proc, path=bam: check_bam(path))
        restored = evidence/(name+'.restored.sam')
        run(prefix+'-bam-to-sam', binary, ['SamFormatConverter',
            'I='+str(bam), 'O='+str(restored)],
            validate=lambda proc, path=restored: check_round_trip(path, bodies))
        run(prefix+'-terminator', binary, ['CheckTerminatorBlock', 'I='+str(bam)])
    if len(registries) == 2:
        results.append(dict(name='native-entrypoint-registry-equivalence',
                            status='PASS' if registries['rupicard'] == registries['rupicard-native'] else 'FAIL'))
    else:
        results.append(dict(name='native-entrypoint-registry-equivalence', status='FAIL',
                            error='a registry probe failed'))
    report = dict(scope='native regression smoke tests; not exhaustive upstream parity',
                  executable_path=str(empty_path), java_environment_removed=True,
                  binaries=binaries, input_sha256={p.name:sha256(p) for p in (reference,sam,targets)},
                  passed=sum(r['status']=='PASS' for r in results),
                  failed=sum(r['status']=='FAIL' for r in results), checks=results)
    (evidence/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(dict(evidence_dir=str(evidence),passed=report['passed'],failed=report['failed'])))
    return 1 if report['failed'] else 0


def check_bam(path):
    assert path.stat().st_size > 28
    assert path.read_bytes()[:2] == b'\x1f\x8b', 'BAM must be BGZF compressed'


def check_round_trip(path, expected):
    assert records(path) == [record_fields(line) for line in expected], 'BAM round trip changed SAM records or tags'


if __name__ == '__main__':
    raise SystemExit(main())
