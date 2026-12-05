"""Independently check assembled bytes and stream-decoded records."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parent
SOURCES = ROOT / 'sources'
STAGING = ROOT / 'staging'
RUNS = ('SRR31209161', 'SRR31209163', 'SRR31209172', 'SRR31209173')


def require(condition, message):
    if not condition:
        raise ValueError(message)


def parse_headers(path):
    lines = path.read_text().strip().split('\n\n')[-1].splitlines()
    return lines[0].split()[1], {
        key.lower(): value.strip()
        for key, value in (line.split(':', 1) for line in lines[1:])
    }


def verify_object(run, obj):
    status, pin = parse_headers(SOURCES / f'{run}.headers')
    require(status == '206', f'{run}: discovery status')
    expected_size = int(pin['content-range'].split('/')[-1])
    require(obj.stat().st_size == expected_size, f'{run}: object size')
    expected_parts = int(pin['etag'].strip('"').split('-')[1])
    sha = hashlib.sha256()
    composite = hashlib.md5()
    receipts = sorted(STAGING.glob(f'{run}.prior.*.headers'))
    if not receipts:
        receipts = [STAGING / f'{run}.{i:04d}.headers' for i in range(expected_parts)]
    position = 0
    actual_parts = 0
    resumed_ranges = 0
    with obj.open('rb') as stream:
        for receipt in receipts:
            status, h = parse_headers(receipt)
            length = int(h['content-length'])
            wanted = f'bytes {position}-{position+length-1}/{expected_size}'
            require(status == '206' and h['content-range'] == wanted
                    and h['etag'] == pin['etag']
                    and h['x-amz-version-id'] == pin['x-amz-version-id']
                    and 0 < length <= 32 * 1024**2
                    and (length % (8 * 1024**2) == 0 or position + length == expected_size),
                    f'{run}: invalid response {receipt.name}')
            tail = receipt.with_suffix('.tail.headers')
            if tail.exists():
                status, h = parse_headers(tail)
                tail_length = int(h['content-length'])
                require(0 < tail_length < length, f'{run}: invalid resumed length')
                tail_start = position + length - tail_length
                tail_range = f'bytes {tail_start}-{position+length-1}/{expected_size}'
                require(status == '206' and h['content-range'] == tail_range
                        and h['etag'] == pin['etag']
                        and h['x-amz-version-id'] == pin['x-amz-version-id'],
                        f'{run}: invalid resumed response {tail.name}')
                resumed_ranges += 1
            remaining = length
            while remaining:
                block = min(remaining, 8 * 1024**2)
                data = stream.read(block)
                require(len(data) == block, f'{run}: truncated part {actual_parts+1}')
                sha.update(data)
                composite.update(hashlib.md5(data).digest())
                remaining -= block
                actual_parts += 1
            position += length
        require(position == expected_size and not stream.read(1), f'{run}: coverage')
    require(actual_parts == expected_parts, f'{run}: multipart boundary count')
    require(f'"{composite.hexdigest()}-{expected_parts}"' == pin['etag'],
            f'{run}: multipart ETag mismatch')
    return dict(bytes=position, sha256=sha.hexdigest(), etag=pin['etag'],
                version_id=pin['x-amz-version-id'], parts=expected_parts, range_responses=len(receipts)+resumed_ranges)


def read_record(stream):
    head = stream.readline()
    if not head:
        return None
    seq, sep, qual = (stream.readline() for _ in range(3))
    require(head.startswith(b'@') and sep.startswith(b'+')
            and qual.endswith(b'\n') and len(qual) == len(seq) and len(seq) > 1,
            'Malformed FASTQ record')
    return head.rstrip(), seq.rstrip(), qual.rstrip()


def ena_records(stream):
    """Yield all complete FASTQ records recoverable from a truncated gzip."""
    try:
        while record := read_record(stream):
            yield record
    except EOFError:
        return


def tool(name):
    return str(Path(os.environ.get('SRA_BIN', ROOT / 'toolkit' /
                    'sratoolkit.3.4.1-mac-arm64' / 'bin')) / name)


def verify_run(run, ena):
    obj = STAGING / f'{run}.sra'
    evidence = verify_object(run, obj)
    env = dict(os.environ, NCBI_SETTINGS=str(ROOT / 'toolkit' / 'user-settings.mkfg'))
    with (STAGING / f'{run}-validate.log').open('wb') as log:
        subprocess.run([tool('vdb-validate'), '-B', 'yes', '-L', 'info', str(obj.relative_to(ROOT))],
                       env=env, cwd=ROOT, stdout=log, stderr=log, check=True)
    read_count = base_count = prefix_count = ena_count = ccs_count = 0
    identifiers = hashlib.sha256()
    pacbio_suffixes = Counter()
    other_name_examples = []
    with (SOURCES / f'{run}-ncbi-prefix.fastq').open('rb') as old, \
            gzip.open(SOURCES / f'{run}.fastq-prefix.gz', 'rb') as ena_prefix, \
            (STAGING / f'{run}-decode.log').open('wb') as log, \
            subprocess.Popen([tool('fastq-dump'), '--split-spot', '--skip-technical',
                              '--origfmt', '--stdout', str(obj.relative_to(ROOT))], env=env,
                             cwd=ROOT, stdout=subprocess.PIPE, stderr=log, bufsize=2**20) as decoder:
        prefix = read_record(old)
        ena_iter = iter(ena_records(ena_prefix))
        ena_record = next(ena_iter, None)
        try:
            while record := read_record(decoder.stdout):
                head, seq, _ = record
                read_count += 1
                base_count += len(seq)
                ccs_count += head.endswith(b'/ccs')
                if run == RUNS[-1]:
                    fields = head.split(b'/')
                    if len(fields) == 3 and fields[-1] == b'ccs':
                        pacbio_suffixes['ccs'] += 1
                    elif len(fields) == 4 and fields[-2] == b'ccs' and fields[-1] in (b'fwd', b'rev'):
                        pacbio_suffixes['ccs/' + fields[-1].decode()] += 1
                    elif len(fields) == 3 and len(fields[-1].split(b'_')) == 2 and all(
                            coordinate.isdigit() for coordinate in fields[-1].split(b'_')):
                        pacbio_suffixes['start_end'] += 1
                    else:
                        pacbio_suffixes['other'] += 1
                        if len(other_name_examples) < 5:
                            other_name_examples.append(head.decode('ascii'))
                identifiers.update(head + b'\n')
                if prefix is not None:
                    require(record == prefix, f'{run}: prior prefix mismatch at {read_count}')
                    prefix_count += 1
                    prefix = read_record(old)
                if ena_record is not None:
                    header, sequence, quality = ena_record
                    accession, original = header.split()
                    require(accession == f'@{run}.{read_count}'.encode()
                            and original.endswith(b'/1')
                            and record == (b'@' + original[:-2], sequence, quality),
                            f'{run}: ENA prefix mismatch at {read_count}')
                    ena_count += 1
                    ena_record = next(ena_iter, None)
        except BaseException:
            decoder.terminate()
            raise
        require(decoder.wait() == 0, f'{run}: decoder failed')
        require(ena_record is None and ena_count >= prefix_count,
                f'{run}: incomplete ENA prefix comparison')
        require(prefix is None and prefix_count == (250 if run == RUNS[-1] else 1000),
                f'{run}: incomplete prefix comparison')
    require(ena['library_layout'] == 'SINGLE', f'{run}: ENA library layout')
    require(read_count == int(ena['read_count']), f'{run}: read totals disagree')
    require(base_count == int(ena['base_count']), f'{run}: base totals disagree')
    evidence.update(reads=read_count, bases=base_count, prior_prefix_matches=prefix_count,
                    ena_prefix_matches=ena_count, ccs_names=ccs_count, name_sha256=identifiers.hexdigest())
    if run == RUNS[-1]:
        require(sum(pacbio_suffixes.values()) == read_count, f'{run}: incomplete name census')
        evidence.update(pacbio_name_classes=dict(pacbio_suffixes),
                        other_name_examples=other_name_examples)
    print(run, json.dumps(evidence), flush=True)
    return run, evidence


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--write', action='store_true')
    parser.add_argument('runs', nargs='*')
    args = parser.parse_args()
    results = ROOT / 'results.json'
    expected = json.loads(results.read_text()) if results.exists() else {}
    require(args.write or bool(expected), 'results.json is missing')
    runs = args.runs or RUNS
    require(set(runs) <= set(RUNS) and len(set(runs)) == len(runs), 'Invalid run selection')
    status, _ = parse_headers(SOURCES / 'pacbio-conditional-negative.headers')
    require(status == '412', 'Wrong conditional request control status')
    with (SOURCES / 'ena-counts.tsv').open() as source:
        ena = {row['run_accession']: row for row in csv.DictReader(source, delimiter='\t')}
    with ThreadPoolExecutor(max_workers=4) as pool:
        checked = dict(pool.map(lambda run: verify_run(run, ena[run]), runs))
    if args.write:
        expected.update(checked)
        results.write_text(json.dumps(expected, indent=2, sort_keys=True) + '\n')
    else:
        target = {run: expected[run] for run in runs} if args.runs else expected
        require(checked == target, 'Result snapshot mismatch')


if __name__ == '__main__':
    main()
