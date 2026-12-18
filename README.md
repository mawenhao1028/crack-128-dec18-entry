# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/mawenhao1028/crack-128-dec18-entry/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/mawenhao1028/crack-128-dec18-entry/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

A tiny, dependency-free Python factorer for up to 128 integers below `2^62`
(including primes and semiprimes with factors near `1e9`). It trial-divides by
every prime below 1000, tests primality with a deterministic Miller-Rabin
witness set that is exact for all 64-bit integers, and splits composites with
Fermat's difference-of-squares (fast for near-square semiprimes) followed by
Brent's variant of Pollard's rho using a deterministic seed sweep - the same
input always produces the same output. Factors are printed in non-decreasing
order with multiplicity, one line per input number, and the program always
exits 0 and uses only the standard library.

## Run it

```sh
# stdin -> stdout
printf '3\n4\n123456789012345678\n1000000007\n' | python3 main.py

# file mode: reads the first file matching /input/*.in
# and writes /output/<same-stem>.out (creating /output if needed)
mkdir -p /input
printf '2\n91\n4294967297\n' > /input/sample.in
python3 main.py
cat /output/sample.out
```

Expected output for the stdin example:

```text
2 2
2 3 3 3 21491747 106377431
1000000007
```

---

Built for the [make.fun](https://make.fun) bounty. Referral code: `k3mzcbjk`.
