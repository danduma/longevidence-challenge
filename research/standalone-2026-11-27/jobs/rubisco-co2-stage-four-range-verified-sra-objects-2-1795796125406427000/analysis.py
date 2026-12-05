"""Fetch S3 upload parts, then assemble only after every response is checked."""
from concurrent.futures import ThreadPoolExecutor
import fcntl
import hashlib
import os
from pathlib import Path
import subprocess
import sys

RUNS = ('SRR31209161', 'SRR31209163', 'SRR31209172', 'SRR31209173')
BLOCK = 8 * 1024**2
BASE = 'https://sra-pub-run-odp.s3.amazonaws.com/sra'
ROOT = Path(__file__).resolve().parent
STAGING = ROOT / 'staging'
SOURCES = ROOT / 'sources'


def headers(path):
    response = path.read_text().strip().split('\n\n')[-1].splitlines()
    return int(response[0].split()[1]), dict(
        (key.lower(), value.strip()) for key, value in
        (line.split(':', 1) for line in response[1:]))


def pin(run):
    status, response = headers(SOURCES / f'{run}.headers')
    assert status == 206
    return (int(response['content-range'].split('/')[1]), response['etag'],
            response['x-amz-version-id'])


def part(run, index, size, tag, version):
    start = index * BLOCK
    end = min(start + BLOCK, size) - 1
    target = STAGING / f'{run}.{index:04d}.part'
    receipt = target.with_suffix('.headers')
    expected = f'bytes {start}-{end}/{size}'

    def checked(path):
        status, response = headers(receipt)
        if (status, response['content-range'], response['etag'],
            response['x-amz-version-id'], path.stat().st_size) != (
                206, expected, tag, version, end - start + 1):
            raise ValueError(f'Unexpected response for {run} {index}')
        return hashlib.md5(path.read_bytes()).digest()

    if target.exists():
        return target, checked(target)
    pending = target.with_suffix('.pending')
    url = f'{BASE}/{run}/{run}'
    curl = ['curl', '-fsS', '--retry', '3', '--connect-timeout', '15',
            '--max-time', '600', '--speed-limit', '1', '--speed-time', '45',
            '-H', f'If-Match: {tag}']
    if pending.exists() and receipt.exists() and 0 < pending.stat().st_size < end - start + 1:
        try:
            status, h = headers(receipt)
        except (IndexError, ValueError):
            status, h = None, {}
        if (status, h.get('content-range'), h.get('etag'), h.get('x-amz-version-id')) == (
                206, expected, tag, version):
            resume_start = start + pending.stat().st_size
            tail = target.with_suffix('.tail.pending')
            tail_header = target.with_suffix('.tail.pending.headers')
            subprocess.run(curl + ['-r', f'{resume_start}-{end}',
                                   '-D', str(tail_header), '-o', str(tail), url], check=True)
            status, h = headers(tail_header)
            if (status, h['content-range'], h['etag'], h['x-amz-version-id'],
                    tail.stat().st_size) != (206, f'bytes {resume_start}-{end}/{size}',
                                             tag, version, end-resume_start+1):
                raise ValueError(f'Unexpected resumed response for {run} {index}')
            with pending.open('ab') as stream:
                stream.write(tail.read_bytes())
            digest = checked(pending)
            tail_header.replace(target.with_suffix('.tail.headers'))
            pending.replace(target)
            return target, digest
    subprocess.run(curl + ['-D', str(receipt), '-o', str(pending),
                           f'{url}?partNumber={index + 1}'], check=True)
    digest = checked(pending)
    pending.replace(target)
    return target, digest


def stage(run, pool):
    from verify import verify_object

    with (STAGING / f'{run}.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        target = STAGING / f'{run}.sra'
        if target.exists():
            result = verify_object(run, target)
            print(run, 'cached', result['sha256'], flush=True)
            return
        assemble(run, pool, target)


def assemble(run, pool, target):
    size, tag, version = pin(run)
    count = (size + BLOCK - 1) // BLOCK
    jobs = [pool.submit(part, run, i, size, tag, version) for i in range(count)]
    downloads = [job.result() for job in jobs]
    parts_md5 = hashlib.md5(b''.join(digest for _, digest in downloads))
    if f'"{parts_md5.hexdigest()}-{count}"' != tag:
        raise ValueError(f'{run}: assembled multipart ETag mismatch')
    pending = STAGING / f'{run}.assembling'
    sha = hashlib.sha256()
    with pending.open('wb') as output:
        for path, _ in downloads:
            data = path.read_bytes()
            sha.update(data)
            output.write(data)
    pending.replace(target)
    print(run, size, tag, sha.hexdigest(), flush=True)


if __name__ == '__main__':
    if any(run not in RUNS for run in sys.argv[1:]):
        sys.exit('Unknown run accession')
    STAGING.mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=int(os.environ.get('SRA_WORKERS', '20'))) as pool:
        for run in sys.argv[1:] or RUNS:
            stage(run, pool)
