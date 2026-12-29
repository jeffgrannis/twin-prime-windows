#!/usr/bin/env python3
"""Verify Why 420? with integer intervals. Python 3.9+, standard library only.

Run: python3 Check_420.py
Optional: python3 Check_420.py --zoom zoom.csv
No inputs, network access, random numbers or floating-point comparisons.
The optional CSV contains the exact corner positions J=16*x and rounded G values.
"""
import argparse
import csv
from math import isqrt
from functools import lru_cache

S = 1 << 120              # scale for natural logs, weights and log-slopes
T = S * S                 # scale for values of G
K = 36                    # shortest series passing the uniform tail test below
LEFT, RIGHT = 4, 62500
ZERO = (0, 0)


def check(test, message):
    if not test:
        raise ArithmeticError(message)


def up(n, d):
    return -((-n) // d)


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def sub(a, b):
    return a[0] - b[1], a[1] - b[0]


def scale(a, k):
    return (a[0]*k, a[1]*k) if k >= 0 else (a[1]*k, a[0]*k)


def product(a, b):
    v = [x*y for x in a for y in b]
    return min(v), max(v)


def show(a, digits=12, unit=T):
    """Both ends must fall in the same rounding bin. Ties round upward."""
    n = 10**digits
    low, high = ((2*x*n+unit)//(2*unit) for x in a)
    check(low == high, 'insufficient precision for display')
    return ('-' if low < 0 else '') + f'{abs(low)//n}.{abs(low)%n:0{digits}d}'


def twice_atanh(a, b):
    """Enclose 2 sum z^(2i+1)/(2i+1), z=a/b in [0,1/3]."""
    check(0 <= 3*a <= b and b > 0, 'log range reduction')
    if a == 0:
        return ZERO
    lo, hi = S*a//b, up(S*a, b)
    aa, bb = a*a, b*b
    left = right = 0
    for i in range(1, 2*K, 2):
        left += 2*lo//i
        right += up(2*hi, i)
        lo, hi = lo*aa//bb, up(hi*aa, bb)
    # The omitted positive tail is at most 9 / (4*(2K+1)*3^(2K+1)).
    return left, right+1


check(9*S < 4*(2*K+1)*3**(2*K+1), 'tail must be smaller than one unit')
LOG2 = twice_atanh(1, 3)


@lru_cache(maxsize=None)
def log_n(n):
    check(n > 0, 'log domain')
    k = n.bit_length()-1
    d = 1 << k
    return add(scale(LOG2, k), twice_atanh(n-d, n+d))


def weight(q):
    """S times log(q)/(2 sqrt(q))."""
    lo, hi = log_n(q)
    r = isqrt(q*T)
    return (lo*S)//(2*(r+1)), up(hi*S, 2*r)


def sieve(n):
    prime = bytearray([1])*(n+1)
    prime[:2] = bytes(2)
    for p in range(2, isqrt(n)+1):
        if prime[p]:
            prime[p*p::p] = bytes((n-p*p)//p+1)
    return prime


def sweep(prime):
    """G is affine in log(x) between corners. J=16*x is integral there."""
    a, b = 16*LEFT, 16*RIGHT
    events = {a: ZERO, b: ZERO}
    for q in range(2, b+1):
        if not prime[q]:
            continue
        w = weight(q)
        # G=W(4x)-4W(x/4). The coincident jumps at x=q add to 1-4=-3.
        for multiple, jump in ((1, 1), (4, -2), (16, -3), (64, 8), (256, -4)):
            j = multiple*q
            if j > b:
                break
            events[j] = add(events.get(j, ZERO), scale(w, jump))
    slope = value = previous = ZERO   # at J=1 the windows are empty
    out = {}
    for j in sorted(events):
        log_j = log_n(j)
        value = add(value, product(slope, sub(log_j, previous)))
        after = add(slope, events[j])
        if j >= a:
            out[j] = (value, slope, after)
        previous, slope = log_j, after
    return out


def direct(j, prime):
    """Independent evaluation from the two windows at x=j/16."""
    def window(k):
        # X=j/k, with k=4 for W(4x) and k=64 for W(x/4).
        center = sub(log_n(j), log_n(k))
        ans = ZERO
        for q in range(2, (4*j-1)//k+1):
            if 4*q*k <= j or not prime[q]:
                continue
            distance = sub(log_n(q), center) if k*q >= j else sub(center, log_n(q))
            ans = add(ans, product(weight(q), sub(scale(LOG2, 2), distance)))
        return ans
    return sub(window(4), scale(window(64), 4))


def overlap(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def sign(a):
    if a[0] > 0:
        return '+'
    if a[1] < 0:
        return '-'
    raise ArithmeticError('unresolved sign')


def leading(rows, keys, count):
    ranked = sorted(keys, key=lambda j: rows[j][0][0], reverse=True)
    for i in range(count):
        check(rows[ranked[i]][0][0] > max(rows[k][0][1] for k in ranked[i+1:]),
              'uncertain rank')
    return ranked[:count]


def pair_deltas(m):
    # The pair q=4m+-1 lies in the right window at both samples m+-2.
    # This returns each term's signed contribution to G(m+2)-G(m-2).
    y = 4*m
    ends = add(log_n(y-8), log_n(y+8))
    return [product(weight(q), sub(scale(log_n(q), 2), ends)) for q in (y-1, y+1)]


def label_check(n, target):
    """Check twice z^(n/6) directly in both rings, using s^2 = -3."""
    for p in (n-1, n+1):
        inv7 = pow(7, -1, p)
        a, b = 1, 0
        for _ in range(n//6):
            # Multiply a+b*s by z=(1+4s)/7.
            a, b = (a-12*b)*inv7 % p, (4*a+b)*inv7 % p
        check((2*a % p, 2*b % p) == tuple(t % p for t in target), 'sixth root label')
    print(f'  n={n}: coefficients of twice the label on each side = {target}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--zoom', help='write an optional CSV of the corners from 101 to 109')
    args = parser.parse_args()
    prime = sieve(16*RIGHT)
    aligned = [n for n in range(42, 4*RIGHT+1, 42) if prime[n-1] and prime[n+1]]
    check(aligned[:2] == [42, 420], 'first two centers')
    print('First two twin centers divisible by 42:', aligned[:2])
    for n in range(84, 420, 42):
        bad = next(p for p in (n-1, n+1) if not prime[p])
        f = next(d for d in range(2, isqrt(bad)+1) if bad % d == 0)
        print(f'  {n:3} excluded by {bad} = {f} x {bad//f}')
    label_check(42, (1, 1))
    label_check(420, (-1, -1))
    # Enumerate independently of the modulus 210 conclusion.
    ms = [m for m in range(3, RIGHT+1) if (4*m)%42 == 0
          and all(prime[p] for p in (m-2, m+2, 4*m-1, 4*m+1))]
    check(all(m%210 == 105 for m in ms), 'necessary congruence')
    check(ms == [105, 2205, 4515, 8295, 22785, 32235, 37275, 54495], 'full list')
    rows = sweep(prime)
    samples = [16*p for p in range(LEFT, RIGHT+1) if prime[p]]
    check((len(rows), len(samples)) == (109153, 6273), 'counts')
    check(leading(rows, rows, 1) == [1684], 'real maximum')
    check(leading(rows, samples, 2) == [1712, 1648], 'two highest prime samples')
    print(f'\n{len(rows):,} real candidates and {len(samples):,} prime samples')
    print('Real maximum at 421/4, leading prime samples at 107 then 103.')
    print('       x               G(x)       log-slope before       after')
    for j in (1648, 1676, 1684, 1712):
        value, before, after = rows[j]
        check(overlap(direct(j, prime), value), 'direct sum disagrees')
        print(f'{show((j,j),2,16):>8}   {show(value):>16}     {show(before,9,S):>14}  {show(after,9,S):>14}')
    check(not any(j in rows for j in range(1677,1684)), 'intervening corner')
    check(weight(419)[0] > weight(421)[1], 'pair alone favors lower corner')
    check(sign(rows[1676][1]) == sign(rows[1676][2]) == sign(rows[1684][1]) == '+'
          and sign(rows[1684][2]) == '-', 'local slopes')
    gap = sub(rows[1712][0], rows[1648][0])
    low, high = pair_deltas(105)
    pair = add(low, high)
    check(sign(gap) == sign(pair) == sign(sub(gap, pair)) == '+', 'contributions')
    ratio = (100*pair[0]*S//gap[1], up(100*pair[1]*S, gap[0]))
    print('\nG(107) - G(103)  ', show(gap))
    print('419 alone        ', show(low))
    print('421 alone        ', show(high))
    print('Both together    ', show(pair), '(' + show(ratio, 6, S) + '%)')
    print('All other primes ', show(sub(gap, pair)))
    print('\n   m       4m     slopes at (4m+1)/4    G(m+2) - G(m-2)')
    peaks, right_wins = [], []
    for m in ms:
        _, before, after = rows[16*m+4]
        diff = sub(rows[16*m+32][0], rows[16*m-32][0])
        check(sign(add(*pair_deltas(m))) == '+', 'two-term bias')
        if sign(before) == '+' and sign(after) == '-':
            peaks.append(m)
        if sign(diff) == '+':
            right_wins.append(m)
        print(f'{m:>6}   {4*m:>6}   {show(before,6,S):>9} {show(after,6,S):>10}   {show(diff):>16}')
    check(peaks == [105, 37275] and len(right_wins) == 5, 'replication counts')
    print('Right-corner local maxima at m =', peaks)
    print('Larger upper sample at m =', right_wins)
    if args.zoom:
        with open(args.zoom, 'w', newline='', encoding='utf-8') as stream:
            out = csv.writer(stream)
            out.writerow(['J', 'x', 'G', 'left_log_slope', 'right_log_slope'])
            for j, (v, p, q) in rows.items():
                if 16*101 <= j <= 16*109:
                    out.writerow([j, show((j,j), 4, 16), show(v, 16), show(p,12,S), show(q,12,S)])
    print('All checks passed.')


if __name__ == '__main__':
    main()
