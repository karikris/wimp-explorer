"""Resume full-length display MAFFT jobs. Native OrthoFinder trees/relations are immutable."""

import argparse
import fcntl
import gzip
import hashlib
import json
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from build_homology_assets import fasta


def atomic_json(path, value):
    temporary = path.with_suffix(path.suffix + ".next")
    temporary.write_text(json.dumps(value, indent=2) + "\n")
    temporary.replace(path)


def repair(assets, jobs, executable, workers):
    jobs.mkdir(parents=True, exist_ok=True)
    lock = (jobs / "runner.lock").open("w")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    version = subprocess.run([str(executable), "--version"], capture_output=True, text=True, check=True)  # noqa: S603 -- operator-selected MAFFT executable, explicit argv
    if "7.526" not in version.stdout + version.stderr:
        raise ValueError('Expected frozen MAFFT 7.526')
    receipt = {
        "tool": str(executable),
        "launcher_sha256": hashlib.sha256(executable.read_bytes()).hexdigest(),
        "version": (version.stdout + version.stderr).strip(),
        "workers": workers,
        "threads_per_job": 2,
        "purpose": "Untrimmed display alignment; no orthology or tree inference",
    }
    atomic_json(jobs / "runner.json", receipt)
    queue = sorted(json.loads((assets / "repair-queue.json").read_text()), key=lambda row: row["genes"])

    def job(row):
        group = row["group"]
        directory = assets / "families" / group[:5] / group
        meta = json.load(gzip.open(directory / "meta.json.gz", "rt"))
        profile = "mafft-7.526-amino-anysymbol-auto-thread2-v1"
        if meta["alignment_state"] == "available" and meta.get("alignment_profile") == profile:
            return "cached"
        work = jobs / group
        work.mkdir(exist_ok=True)
        existing = work / "receipt.json"
        if existing.exists() and json.loads(existing.read_text()).get("state") == "failed":
            return "failed"
        genes = [json.loads(line) for line in gzip.open(directory / "genes.jsonl.gz", "rt")]
        unique = {r["sequence_sha256"]: r["sequence"] for r in genes}
        for sha, seq in unique.items():
            if not (hashlib.sha256(seq.encode()).hexdigest() == sha):
                raise ValueError('Validation failed: hashlib.sha256(seq.encode()).hexdigest() == sha')
        key = hashlib.sha256(json.dumps(sorted(unique.items()), separators=(",", ":")).encode()).hexdigest()
        run = {
            "group": group,
            "state": "running",
            "sequence_set_sha256": key,
            "unique_proteins": len(unique),
            "loci": len(genes),
            "started": time.time(),
            "tool": receipt,
        }
        atomic_json(existing, run)
        try:
            input_file = work / "input.fa"
            input_file.write_text("".join(">S" + sha + "\n" + seq + "\n" for sha, seq in unique.items()))
            args = [str(executable), "--amino", "--anysymbol", "--thread", "2", "--auto", str(input_file)]
            if len(unique) == 1:
                aligned = {"S" + sha: seq for sha, seq in unique.items()}
                (work / "alignment.fa").write_text(
                    "".join(">" + sha + "\n" + seq + "\n" for sha, seq in aligned.items())
                )
            else:
                with (work / "alignment.fa").open("w") as out, (work / "mafft.log").open("w") as log:
                    subprocess.run(args, stdout=out, stderr=log, check=True, timeout=3600)  # noqa: S603 -- operator-selected MAFFT executable, explicit argv
                aligned = fasta(work / "alignment.fa")
            if not (set(aligned) == {"S" + sha for sha in unique}):
                raise ValueError("Validation failed: set(aligned) == {'S' + sha for sha in unique}")
            if not (len({len(seq) for seq in aligned.values()}) == 1):
                raise ValueError('Validation failed: len({len(seq) for seq in aligned.values()}) == 1')
            if not (all(aligned["S" + sha].replace("-", "") == seq for sha, seq in unique.items())):
                raise ValueError("Validation failed: all((aligned['S' + sha].replace('-', '') == seq for sha, seq in unique.items()))")
            temp = directory / "genes.jsonl.gz.next"
            with gzip.open(temp, "wt") as f:
                for r in genes:
                    r["aligned"] = aligned["S" + r["sequence_sha256"]]
                    f.write(json.dumps(r, separators=(",", ":")) + "\n")
            temp.replace(directory / "genes.jsonl.gz")
            meta.update(
                alignment_state="available",
                alignment_source="fresh_untrimmed_mafft_7.526",
                alignment_profile=profile,
                display_alignment_sequence_set_sha256=key,
                native_tree_alignment="Original OrthoFinder inference alignment, independent of display alignment",
            )
            temp = directory / "meta.json.gz.next"
            with gzip.open(temp, "wt") as f:
                json.dump(meta, f, separators=(",", ":"))
            temp.replace(directory / "meta.json.gz")
            run.update(
                state="complete",
                finished=time.time(),
                alignment_sha256=hashlib.sha256((work / "alignment.fa").read_bytes()).hexdigest(),
                args=args,
                integrity_passed=True,
            )
        except (OSError, ValueError, RuntimeError, KeyError, EOFError, subprocess.SubprocessError) as error:
            run.update(state="failed", finished=time.time(), error=repr(error))
        atomic_json(existing, run)
        return run["state"]

    counts = {"complete": 0, "cached": 0, "failed": 0, "total": len(queue)}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        pending = [pool.submit(job, row) for row in queue]
        for future in as_completed(pending):
            state = future.result()
            counts[state] += 1
            atomic_json(jobs / "progress.json", dict(counts, updated=time.time()))
            if sum(counts[k] for k in ["complete", "cached", "failed"]) % 100 == 0:
                print(counts, flush=True)
    print(counts, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--assets", type=Path, required=True)
    p.add_argument("--jobs", type=Path, required=True)
    p.add_argument("--mafft", type=Path, required=True)
    p.add_argument("--workers", type=int, default=8)
    a = p.parse_args()
    if not (1 <= a.workers <= 8):
        raise ValueError('Validation failed: 1 <= a.workers <= 8')
    repair(a.assets.resolve(), a.jobs.resolve(), a.mafft.resolve(), a.workers)
