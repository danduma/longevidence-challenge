"""Regenerate HOFF features using the released full-input batch composition and pooling."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import time
from zipfile import ZipFile

import numpy as np
import torch
from transformers import AutoModel, AutoTokenizer
import transformers

from archive_data import ARCHIVE, archive_data

CHECKPOINT = 'facebook/esm2_t33_650M_UR50D'
REVISION = '08e4846e537177426273712802403f7ba8261b6c'


def sha256(path):
    with path.open('rb') as source:
        return hashlib.file_digest(source, 'sha256').hexdigest()


def save(path, **arrays):
    temporary = path.with_suffix('.partial')
    with temporary.open('wb') as output:
        np.savez(output, **arrays)
    temporary.replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--model-dir', type=Path)
    parser.add_argument('--device', choices=('cpu', 'cuda', 'mps'), default='cpu')
    parser.add_argument('--resume-dir', required=True, type=Path)
    parser.add_argument('--max-new-batches', type=int)
    args = parser.parse_args()
    with ZipFile(ARCHIVE) as archive:
        name, = [name for name in archive.namelist() if name.endswith('/rubisco_datasets_embed_input.csv')]
        input_rows = list(csv.DictReader(io.StringIO(archive.read(name).decode())))
    rows, _, _, _ = archive_data()
    wanted = {row['variant_id']: i for i, row in enumerate(rows)}
    matrix = np.full((len(rows), 1280), np.nan, dtype=np.float32)
    checkpoint = str(args.model_dir) if args.model_dir else CHECKPOINT
    kwargs = {'local_files_only': True} if args.model_dir else {'revision': REVISION}
    ids = np.array([row['variant_id'] for row in rows])
    recipe = {
        'archive_sha256': sha256(ARCHIVE),
        'script_sha256': sha256(Path(__file__)),
        'checkpoint': REVISION if not args.model_dir else {
            name: sha256(args.model_dir / name)
            for name in ('config.json', 'model.safetensors', 'special_tokens_map.json',
                         'tokenizer_config.json', 'vocab.txt')
        },
        'device': args.device,
        'torch': str(torch.__version__),
        'transformers': transformers.__version__,
        'torch_threads': torch.get_num_threads(),
        'cuda': torch.version.cuda,
        'device_name': torch.cuda.get_device_name() if args.device == 'cuda' else None,
    }
    args.resume_dir.mkdir(parents=True, exist_ok=True)
    metadata = args.resume_dir / 'recipe.json'
    if metadata.exists():
        if recipe != json.loads(metadata.read_text()):
            raise SystemExit('Checkpoint recipe differs. Use a fresh resume directory.')
    else:
        if any(args.resume_dir.iterdir()):
            raise SystemExit('Resume directory has files but no recipe.')
        metadata.write_text(json.dumps(recipe, indent=2) + '\n')

    model = None
    count = 0
    start = time.monotonic()
    with torch.no_grad():
        for offset in range(0, len(input_rows), 16):
            batch = input_rows[offset:offset + 16]
            selected = [(i, wanted[row['variant_id']]) for i, row in enumerate(batch)
                        if row['variant_id'] in wanted]
            if not selected:
                continue
            checkpoint_file = args.resume_dir / f'batch-{offset:05d}.npz'
            source_rows, destinations = map(list, zip(*selected))
            if checkpoint_file.exists():
                with np.load(checkpoint_file, allow_pickle=False) as cached:
                    np.testing.assert_array_equal(cached['ids'], ids[destinations])
                    pooled = cached['emb']
            else:
                if args.max_new_batches is not None and count >= args.max_new_batches:
                    break
                if model is None:
                    tokenizer = AutoTokenizer.from_pretrained(checkpoint, do_lower_case=False, **kwargs)
                    model = AutoModel.from_pretrained(
                        checkpoint, use_safetensors=True, **kwargs
                    ).to(args.device).eval()
                sequences = [''.join(row['aa_sequence'].split()) for row in batch]
                tokens = tokenizer(sequences, return_tensors='pt', padding=True, truncation=True).to(args.device)
                hidden = model(**tokens).last_hidden_state
                mask = tokens['attention_mask'].unsqueeze(-1).to(hidden.dtype)
                means = (hidden * mask).sum(dim=1) / mask.sum(dim=1).clamp(min=1)
                pooled = means[source_rows].float().cpu().numpy()
                assert pooled.shape == (len(destinations), 1280) and np.isfinite(pooled).all()
                save(checkpoint_file, ids=ids[destinations], emb=pooled)
                count += 1
            assert pooled.shape == (len(destinations), 1280) and np.isfinite(pooled).all()
            matrix[destinations] = pooled
    valid = np.isfinite(matrix).all(axis=1)
    if valid.all():
        save(args.output, ids=ids, emb=matrix)
    print(json.dumps({'device': args.device, 'new_batches': count, 'durable_rows': int(valid.sum()),
                      'total_rows': len(ids), 'complete': bool(valid.all()),
                      'embedding_seconds': time.monotonic() - start}))


if __name__ == '__main__':
    main()
