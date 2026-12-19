import os
from math import gcd

# Sum of divisors for batches of 64-bit integers: deterministic
# Miller-Rabin for n < 2^64, small factors out through one gcd against
# a primorial, Pollard-Brent rho for the hard semiprimes, then the
# product of (p^(e+1) - 1) / (p - 1) over prime powers.
_SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59,
          61, 67, 71, 73, 79, 83, 89, 97)
_PRIMORIAL = 1
for _p in _SMALL:
    _PRIMORIAL *= _p
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in _SMALL:
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def rho(n):
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    y = 2
    c = 1
    m = 128
    while True:
        g = 1
        r = 1
        q = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if m < r - k else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1
        y = 2 + c


def factor(n, out):
    if n == 1:
        return
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        for p in _SMALL:
            while n % p == 0:
                out.append(p)
                n //= p
            if n == 1:
                return
    if is_prime(n):
        out.append(n)
        return
    d = rho(n)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    out = []
    factor(x, out)
    out.sort()
    total = 1
    i = 0
    while i < len(out):
        p = out[i]
        e = 1
        i += 1
        while i < len(out) and out[i] == p:
            e += 1
            i += 1
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    out_dir = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), 'rb') as f:
        data = list(map(int, f.read().split()))
    cache = {}
    lines = []
    for x in data[1:1 + data[0]]:
        got = cache.get(x)
        if got is None:
            got = str(sigma(x))
            cache[x] = got
        lines.append(got)
    out_name = name[:-2] + 'out' if name.endswith('.in') else name + '.out'
    with open(os.path.join(out_dir, out_name), 'w') as f:
        f.write('\n'.join(lines) + ('\n' if lines else ''))


main()
