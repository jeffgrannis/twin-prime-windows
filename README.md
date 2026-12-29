# Twin-prime windows

**Why 420?** · Jeff Grannis · Working note 1.0 · 29 December 2026

After 42, the next multiple of 42 between twin primes is 420. Divide by four and the center falls at 105, halfway between 103 and 107. These are the two highest prime samples in [Why 107?](https://github.com/jeffgrannis/rh/blob/main/notes/Why_107.md).

$$
4\cdot103=419-7,\qquad 4\cdot105=420,\qquad 4\cdot107=421+7.
$$

How much of 107’s lead over 103 comes from the two primes 419 and 421? Their signed contributions nearly cancel. Together they account for **7.254045%** of the difference in the weighted sum.

[Read the derivation](Why_420.md) · [Read the four-page PDF](Why_420.pdf) · [View the poster](Why_420.png) · [Inspect the checks](data/verification.txt)

![The weighted sum rises through 419 divided by four and turns downward at 421 divided by four. Among prime inputs, 107 ranks first and 103 second.](Why_420.png)

## What the arithmetic explains

The [42 condition](https://github.com/jeffgrannis/twin-prime-centers/blob/main/Twin_Centers_42.md) compares two sixth-root labels at a twin-prime center. They agree at both 42 and 420. The common label changes from $\eta$ to $-\eta$.

For a positive integer $m$, suppose $42\mid 4m$ and all four numbers $m-2,m+2,4m-1,4m+1$ are prime. Then $m\equiv105\pmod{210}$. The first possibility works.

The note also proves that the terms for $4m-1$ and $4m+1$ together make a positive contribution to $G(m+2)-G(m-2)$ whenever $m\ge21$ and both are prime. Other primes can reverse the result.

## What the finite check shows

| Test | Result |
| --- | --- |
| Maximum over all real inputs from 4 through 62,500 | $x=421/4=105.25$ |
| Highest two of 6,273 prime samples | 107, then 103 |
| Midpoints through 62,500 meeting the four-prime and divisibility conditions | 8 |
| Cases with a local maximum at $m+1/4$ | 2, at $m=105$ and $m=37{,}275$ |
| Cases where $G(m+2)>G(m-2)$ | 5 of 8 |

The conditions were chosen after observing the peaks. At the next matching midpoint, 2,205, the lower prime wins. Neither the Riemann hypothesis nor the twin prime conjecture follows from this calculation.

## Reproduce the results

Run from the repository root with Python 3.9 or later. The [checker](Check_420.py) uses the standard library and runs offline.

```sh
python3 Check_420.py
```

The program checks 109,153 corners and boundaries using integer intervals. It independently evaluates the two windows at the four highlighted inputs. A successful run ends with `All checks passed.`

To regenerate the [verification transcript](data/verification.txt) and [plot data](data/zoom.csv) without changing the reference files, run the following in a POSIX shell.

```sh
mkdir -p rerun
python3 Check_420.py --zoom rerun/zoom.csv > rerun/verification.txt
diff -u data/verification.txt rerun/verification.txt
diff -u data/zoom.csv rerun/zoom.csv
```

The CSV records the integer index $J=16x$, the input, the weighted sum and the left and right slopes with respect to $\log x$ from 101 to 109. The poster zooms in on 103 through 107. Both comparisons should produce no differences.

## Version and credit

[SHA256SUMS](SHA256SUMS) records the digests of the distributed files. Check them with `sha256sum -c SHA256SUMS` or `shasum -a 256 -c SHA256SUMS`. The digest on the poster refers to [Why_420.md](Why_420.md).

For citation, see [CITATION.cff](CITATION.cff) and include the commit you consulted. Computation and drafting were assisted by ChatGPT. This working note is open to independent review.
