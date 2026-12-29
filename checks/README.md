# Voter size verification

Yihao WANG (individual contributor)

Use Python 3.10 or later with the standard library. Run from this directory and pass the paths to the original EPFL and submitted BLIFs.

```sh
python reference_check.py ../random_control/voter.blif
python proofcheck.py ../best_results/size/voter_size_2027.blif
python generate.py
python simulation.py ../random_control/voter.blif ../best_results/size/voter_size_2027.blif
```

The first command verifies the original majority predicate for all 1,001 inputs by propagating every reachable state across disjoint supports. Its input is the [reference BLIF](https://github.com/lsils/benchmarks/blob/master/random_control/voter.blif) with SHA-256 `542214e933efbcd563aebf9a3a7487dfb596c823af2e62f72b105b2dae1ed597`.

The second command verifies the proposed circuit separately using `identity.json`. It reads the submitted gates, enumerates each local equation on every assignment, checks the final comparator for both output values and cancels the intermediate terms. This proves the same majority threshold. The final error interval is an integer rounding bound, so this check is exact.

The third command rebuilds the candidate and certificate in `generated/` from the selected count plan. It reads no other mapping. The generated BLIF has SHA-256 `183aa45670e1d336ef9baedf354ba20dad18bc1125c01ca120373df88f50f3c6`.

The last command is an additional direct comparison on 1,048,576 inputs, half of which are drawn from the narrow range of 499 to 502 ones.

The method uses weighted counts and local conservation checks following [PR #165](https://github.com/lsils/benchmarks/pull/165) and earlier work [#45](https://github.com/lsils/benchmarks/pull/45), [#51](https://github.com/lsils/benchmarks/pull/51), and [#125](https://github.com/lsils/benchmarks/pull/125). The count plan, weighted offsets, join of two parallel paths, generator, and verification programs were developed for this entry.
