import os
from math import cbrt, gcd, isqrt

SMALL_PRIMES = (
    3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71,
    73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151,
    157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229, 233,
    239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313, 317,
    331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409, 419,
    421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503,
    509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607,
    613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691, 701,
    709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809, 811,
    821, 823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911,
    919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997,
)
PROD_SMALL = 0x5f078618e8121e1f0c58af3f5c7ea54bf9d7252d30ba9f7f2cb32c769026de448a966727b6a2ff98f3af23d786cf703b4e611acf6a8d9e83b387d1c20dfd8d592e40d191435e3b5006884ce6d32bca20d6280e017e137857afc661df04505fca231e50c83a24667433a54f14ae0570734f43e41399d618a965dc9778de5e818991d8cc2adfb89bbfb2cba37dbbfd5a830fb7935fc6561f5c0dfd6189d7b9fa420a4102ca795dfd0bb976a134b


_MR_SMALL = (2, 7, 61)
_MR_LARGE = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n, _s=_MR_SMALL, _l=_MR_LARGE):
    nm1 = n - 1
    s = (nm1 & -nm1).bit_length() - 1
    d = nm1 >> s
    bases = _s if n < 4759123141 else _l
    for a in bases:
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == nm1:
                break
        else:
            return False
    return True


def _pollard_brent(n, _gcd=gcd):
    c = 1
    while True:
        y = 2
        r = 1
        g = 1
        while g == 1:
            x = y
            if r >= 32:
                for _ in range(r >> 5):
                    y = (y * y + c) % n; y = (y * y + c) % n
                    y = (y * y + c) % n; y = (y * y + c) % n
                    y = (y * y + c) % n; y = (y * y + c) % n
                    y = (y * y + c) % n; y = (y * y + c) % n
                    y = (y * y + c) % n; y = (y * y + c) % n
                    y = (y * y + c) % n; y = (y * y + c) % n
                    y = (y * y + c) % n; y = (y * y + c) % n
                    y = (y * y + c) % n; y = (y * y + c) % n
                    y = (y * y + c) % n; y = (y * y + c) % n
                    y = (y * y + c) % n; y = (y * y + c) % n
                    y = (y * y + c) % n; y = (y * y + c) % n
                    y = (y * y + c) % n; y = (y * y + c) % n
                    y = (y * y + c) % n; y = (y * y + c) % n
                    y = (y * y + c) % n; y = (y * y + c) % n
                    y = (y * y + c) % n; y = (y * y + c) % n
                    y = (y * y + c) % n; y = (y * y + c) % n
            else:
                for _ in range(r):
                    y = (y * y + c) % n
            if r >= 64:
                for _ in range(r >> 6):
                    ys = y
                    q = 1
                    for _ in range(8):
                        y = (y * y + c) % n; d1 = x - y
                        y = (y * y + c) % n; d2 = x - y
                        y = (y * y + c) % n; d3 = x - y
                        y = (y * y + c) % n
                        q = (q * ((d1 * d2) * (d3 * (x - y)))) % n
                        y = (y * y + c) % n; d1 = x - y
                        y = (y * y + c) % n; d2 = x - y
                        y = (y * y + c) % n; d3 = x - y
                        y = (y * y + c) % n
                        q = (q * ((d1 * d2) * (d3 * (x - y)))) % n
                    g = _gcd(q, n)
                    if g != 1:
                        break
            else:
                ys = y
                q = 1
                for _ in range(r):
                    y = (y * y + c) % n
                    q = (q * (x - y)) % n
                g = _gcd(q, n)
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = _gcd(x - ys, n)
        if g < n:
            return g
        c += 1


def factor(
    n,
    _gcd=gcd,
    _isqrt=isqrt,
    _cbrt=cbrt,
    _primes=SMALL_PRIMES,
    _prod=PROD_SMALL,
    _mr=_is_prime,
    _rho=_pollard_brent,
):
    tz = (n & -n).bit_length() - 1
    if tz:
        factors = [2] * tz
        n >>= tz
    else:
        factors = []
    if n > 1:
        g = _gcd(n, _prod)
        if g > 1:
            lim = _isqrt(g) if g < 994009 else 997
            for p in _primes:
                if p > lim:
                    break
                if not g % p:
                    g //= p
                    factors.append(p)
                    n //= p
                    while not n % p:
                        factors.append(p)
                        n //= p
                    if g == 1:
                        break
                    if g < 994009:
                        lim = _isqrt(g)
            if g > 1:
                factors.append(g)
                n //= g
                while not n % g:
                    factors.append(g)
                    n //= g
    if n > 1:
        stack = [(n, 1)]
        while stack:
            v, mult = stack.pop()
            if v < 1018081:
                factors.extend([v] * mult)
                continue
            r = _isqrt(v)
            if r * r == v:
                stack.append((r, mult * 2))
                continue
            if _mr(v):
                factors.extend([v] * mult)
                continue
            if v >= 1027243729:
                c3 = round(_cbrt(v))
                if c3 * c3 * c3 == v:
                    stack.append((c3, mult * 3))
                    continue
            a = r + 1
            d2 = a * a - v
            b = _isqrt(d2)
            if b * b == d2:
                stack.append((a - b, mult))
                stack.append((a + b, mult))
                continue
            d = _rho(v)
            stack.append((d, mult))
            stack.append((v // d, mult))
    if len(factors) == 1:
        return str(factors[0])
    factors.sort()
    return " ".join(map(str, factors))


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    in_name = next(f for f in os.listdir(in_dir) if f.endswith(".in"))
    in_path = os.path.join(in_dir, in_name)
    out_path = os.path.join(out_dir, in_name[:-3] + ".out")

    with open(in_path, "rb") as f:
        nums = list(map(int, f.read().split()))
    n_count = nums[0]

    cache = {}
    out = []
    _factor = factor
    for x in nums[1 : 1 + n_count]:
        line = cache.get(x)
        if line is None:
            line = _factor(x)
            cache[x] = line
        out.append(line)

    payload = ("\n".join(out) + "\n").encode("ascii")
    try:
        with open(out_path, "wb") as f:
            f.write(payload)
    except FileNotFoundError:
        os.makedirs(out_dir, exist_ok=True)
        with open(out_path, "wb") as f:
            f.write(payload)


if __name__ == "__main__":
    main()
