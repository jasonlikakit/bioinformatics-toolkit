"""Compare exact-matching routines with equal inputs and measured local time."""

import argparse
import random
import statistics
import time

from bioinformatics_toolkit.sequence import kmp_search, motif_positions


def measure(function, text: str, pattern: str, repeat: int) -> tuple[list[int], float]:
    timings = []
    result = []
    for _ in range(repeat):
        start = time.perf_counter()
        result = function(text, pattern)
        timings.append(time.perf_counter() - start)
    return result, statistics.median(timings)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--length", type=int, default=100_000)
    parser.add_argument("--repeat", type=int, default=5)
    options = parser.parse_args()
    if options.length < 20 or options.repeat < 1:
        parser.error("length must be >= 20 and repeat must be positive")
    rng = random.Random(17)
    text = "".join(rng.choices("ACGT", k=options.length))
    pattern = text[10:20]
    baseline, baseline_time = measure(motif_positions, text, pattern, options.repeat)
    result, kmp_time = measure(kmp_search, text, pattern, options.repeat)
    if result != baseline:
        raise AssertionError("Implementations disagree")
    print(f"Input: {len(text):,} bases; motif: {len(pattern)} bases; matches: {len(result)}")
    print(f"Window matching: {baseline_time * 1000:.3f} ms (median)")
    print(f"KMP matching:    {kmp_time * 1000:.3f} ms (median)")
    print("Results agree. Timings depend on hardware, input and Python overhead.")


if __name__ == "__main__":
    main()
