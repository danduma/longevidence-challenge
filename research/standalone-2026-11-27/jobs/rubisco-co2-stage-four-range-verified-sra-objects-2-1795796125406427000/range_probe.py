"""Fetch and verify small conditional samples against the staged objects."""
import argparse
from pathlib import Path
import subprocess

from verify import ROOT, RUNS, SOURCES, STAGING, parse_headers, require


def check_probes(fetch=False):
    for run in RUNS:
        url = f'https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}'
        _, pin = parse_headers(SOURCES / f'{run}.headers')
        total = int(pin['content-range'].split('/')[-1])
        with (STAGING / f'{run}.sra').open('rb') as stream:
            for label, start in [('first-boundary', 8 * 1024**2 - 2048),
                                 ('tail', total - 4096)]:
                end = start + 4095
                path = Path(SOURCES / f'{run}-fresh-{label}')
                receipt = path.with_suffix('.headers')
                body = path.with_suffix('.bin')
                if fetch:
                    subprocess.run(['curl', '-fsS', '--max-time', '20', '-r', f'{start}-{end}',
                                    '-H', f"If-Match: {pin['etag']}", '-D', str(receipt),
                                    '-o', str(body), url], cwd=ROOT, check=True)
                status, response = parse_headers(receipt)
                require((status, response['content-range'], response['etag'],
                         response['x-amz-version-id']) ==
                        ('206', f'bytes {start}-{end}/{total}', pin['etag'],
                         pin['x-amz-version-id']), f'{run} {label}: probe identity')
                stream.seek(start)
                observed = body.read_bytes()
                require(len(observed) == 4096 and observed == stream.read(4096),
                        f'{run} {label}: probe byte mismatch')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--fetch', action='store_true')
    check_probes(parser.parse_args().fetch)
    print('Eight conditional 4096-byte probes agree with the local objects.')
