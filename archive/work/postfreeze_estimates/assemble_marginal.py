"""Assemble complete ranges from the recovery paths, with MD5 as the release gate."""
import time

from verified_marginal_recovery import CHUNK, CUTOFF, META, ORIGINAL, RECOVERY, ROOT, SIZE, verify, width_at


def full_ranges(start):
    width = width_at(start)
    stem = ORIGINAL / f'{start}-{start + width}'
    candidates = [ROOT / directory / f'{start}.prefix'
                  for directory in ('verified_recovery', 'midrange_verified', 'outer_verified')]
    candidates.extend(stem.with_suffix(ext) for ext in ('.verified-middle', '.verified-outer', '.part', '.assist'))
    candidates.extend((RECOVERY / f'{start}.unverified', stem.with_suffix('.resume')))
    for path in candidates:
        try:
            stat = path.stat()
        except FileNotFoundError:
            continue
        if stat.st_size == width:
            known = (path.suffix in ('.prefix', '.verified-middle', '.verified-outer', '.assist')
                     or stat.st_mtime_ns < CUTOFF)
            yield (int(known), stat.st_mtime_ns, str(path)), path


if __name__ == '__main__':
    starts = list(range(0, SIZE, CHUNK))
    previous = None
    for _ in range(240):
        if META.exists():
            break
        parts = [max(full_ranges(s), default=(None, None), key=lambda x: x[0]) for s in starts]
        fingerprint = [f for f, _ in parts]
        if all(fingerprint) and fingerprint != previous:
            previous = fingerprint
            try:
                if verify([p for _, p in parts]):
                    break
            except (FileNotFoundError, AssertionError) as exc:
                print('Some ranges changed during assembly', str(exc), flush=True)
        time.sleep(20)
