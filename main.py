# SPDX-License-Identifier: MIT
"""Fastest Python factorer for up to 128 integers below 2^62.

Pipeline:
  1. One batch gcd (product/remainder tree) against the primorial of the
     primes up to 10000 strips every small prime factor of every input.
  2. A size-tiered deterministic Miller-Rabin test (exact below 2^64)
     recognises prime remainders, usually after a single base.
  3. Composite remainders are split by Pollard's rho with Brent's cycle
     search, packed four moduli at a time through the CRT: one walk modulo
     the product of four numbers advances all four walks at once, and a
     batched gcd reveals whichever factor collided first.
"""
import os
from math import gcd, isqrt

# Product of all primes <= 10000, hex encoded (14277 bits).
PRIMORIAL = int(
    "1dcf29f2b1860c4bea4dfa821fc7e38f0beed4d59b3408ff58c66bb21b2c758c7f7e2075a5011bd8244e7e056f"
    "5a74c244cbbd11a995980395503d3b2f143911e6c9573e8c385322a64ba44059905202ab85661ec426b084b435"
    "3d3f9cd3f69d5039256a9e18dd4ee79144d354c0f3552577defab15b11ab1b1b1b2e354d97d433ef6b5b658a6f"
    "67093fe0d07594b978c0a3feb900816da9117b72fcf798114365311acba13bd5e3b4b0727bb0b1af41cae11777"
    "e2dd1999fda0e9963a42a43566e4e51988673942a699a1d28f910c105b2e8554da9a54a07bc691fc5a5a073dee"
    "773d30645958644cc509ba78c6f3ecc4214e6871728f26ba5f9815d57acac2ea80c90ddcb85a7623dcfb9de3f8"
    "6f52a254fcc35bc590b60d7b7c042fc18d706124b19e9ce36350140758df8781b499fa96fb415fa9bb07d3bb3f"
    "9f403bf615a9b872b25648d19cdea9fc929d9f4a56914496d5c8629c969b468e8ac6d196fcfe1286f8877afd57"
    "9d6aa3a4f8cf056a8158753578a21a49a4af92df820233831b6fe2b14e765c863c0de31f7f9343bc80c8c4a2f0"
    "b81c8d1a0f300c3b2cb1e60771d93a6066a3e953afe74c13e2bce8c81a90e26f8c02fd62e97cb6d6aee8368a01"
    "60cc430d4f06ad38f72d213b2d0571f6b6d0536de7c96906784213ccc29fd7f66c09518def64216d08aa923349"
    "5148ec6aa35d6be8e03dae39a7cbc3fdf18dad8254f0e30c3c6bd950e1348ca870d0892f3307a1ebd0bf5203f1"
    "408327e7ac7ef60e9eafb6b06c4049f76028af618d0996c27d24bff070059ea2601751ef26219e6692754d23f8"
    "a2689bfc16b49ac73b5cdbc3a7e5b75f0b035b187541f960b0362196b2d4087b8d2dad1210b042abdc00c09827"
    "4ef91e3061c78af54081c6d619515c68e0f1db37ecdaba44b6a8381014f7b9dd2215c907a2428e85fe558f8a88"
    "a4bd8a89ca70398cc1192326717eb51056b18c4e6b1136a5e439e1e160e8138326d57608edae1d3625d80a4f66"
    "848b71a7f54c626efd2a725aaa977fb6d597c563901bcb577bca18f7521f96cf30343e46cd0e98f561d1798111"
    "7223dd110136530b3c1676cf144ad6e70dcf14cc1c5ff8b89978b54d394d77e42d8301415c650c53d7d897488d"
    "5364dfdae96a73907dcaa3650b36e75f6932f9b674202ea6a6ab3cc40e883aea56d4dcd31d5ee368da9bca70b2"
    "7d1b94ede3971c446950bf80e6504a9de7dd826f6d2be7c121910724fbc8ece9633bb916252089ce7201db5ba9"
    "54623ecdab08ddf5e9950544514254918dc2a49c567b42db698ea7c2494e1b321851eac1618642d5d02d547293"
    "93824355f2b44193ff173ebd181ebae4646d033a00ce65fcadaefee0d621ea9af6d0ee374bed57d3c2924b8887"
    "008a4d4b04890079044cb932dce5b079845f2d6e9a3ecdc42602d5a25ce9268b32c8541fa322a8d8bf5a76795a"
    "72f29b8dd9d34b0c0cee332ac9115831264b59dbbd32a087df61f085f4cfad765341410e11d5bce76a4430a6a7"
    "89facc1bfb46dc5412e1fad589c491e0ba4be2f295685af2afcd6d8d49f804aa8bb585dc3d34da2f9d58571345"
    "67438d0ab4e62f254c40eab21274931344e6d31c608a4060ef2b6da6e0966ff163b5d26f1f69bea023ac2c1607"
    "879baddb116e92ea6cd4ff9376b42ff09c3110f8f7893eb5def1e9cfa8e688070c78178fdb719774d00287afb6"
    "93ac06596162b41a5bec947ebb13fe1f54fa2c8212d73b46ec39987fa5269a2ce5132fc10a42a75c799499c959"
    "0503c00939c305f3fa0e744071dfad63e01c66ee82921f91dd0abaa60bb95507ce8b777053578f392b02d4f8be"
    "a970907ab229152dc98112840808c16a27140cb2dc9544ea2fc015c6e99c3fe31b76a218932958fff4e35df359"
    "0fb4086ce054c212a4c4f521428fc79b877268490dd1b5f833561ecd9b623723d4f30b488bd1908e81cf571484"
    "d7e9c28c472c15d8144efe1332c5beb3f5e10d573e8c0fd15ea1fde15f728ff39f92af4c6e56520f5d45cff480"
    "f07b430574813a8cab73d8608a962a8b48e71bc6a0059cff41f1438524da8beb07b0ed4e07ab32e3b00f362d29"
    "91f6b7db8c6029f07bb62728391310bb906e2feff20b67612c444f1ec641f42477d4f12a3f87042f00262ef637"
    "a96c465c1d32951cf44349a794f66395ebcbc46ec40381f8f3a8605741f3c7849d469e51983a9d09e9dca379d7"
    "f4105abb2906342d3fbb7b3a68fa4d6db0ff83efac965af7720b7949c3eb52dd2654165f1430955a0f540dc7b7"
    "9d3dc2112af74004a7a856ee3d854446f3a4d594ec22486745cd1fbc9f4e36827b491bd9452971d780dc37a859"
    "0f2efb03619f7df79497aeb8ef8d1d7af0f576758004d9aa573a5d6571a57097741d4e552c46dec2a4ef0660b7"
    "471957fc4da8a780ab3e401eeac9e79a4ef2f72098f16129affdd72db08e38af3a2ee0fcca56242b11d5cf8a76"
    "bc1b9ac4c518dde57fb8c53680e0099eb459196197104a4d2649ecf35166",
    16,
)

# Primes up to 1000: used to unpack the small factors the batch gcd found.
SMALL = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67,
    71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139,
    149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223,
    227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293,
    307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383,
    389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463,
    467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563, 569,
    571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643, 647,
    653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739, 743,
    751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829, 839,
    853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941,
    947, 953, 967, 971, 977, 983, 991, 997,
)
TINY = SMALL[:12]


def is_prime(n):
    """Deterministic Miller-Rabin, exact for every n below 2^64.

    The base set shrinks with n: {2,7,61} decides n < 2^32, the first five
    prime bases decide n < 2152302898747, the first seven decide
    n < 341550071728321, and the well-known seven-base set
    {2,325,9375,28178,450775,9780504,1795265022} decides n < 2^64.
    Composites almost always fail on the first base tried.
    """
    if n < 2:
        return False
    for p in TINY:
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4294967296:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    for a in bases:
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


def brent(n):
    """One proper factor of composite n: Pollard rho, Brent cycle search,
    differences accumulated into a product so one gcd covers 16 steps."""
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = batch = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                batch = 16 if r - k > 16 else r - k
                for _ in range(batch):
                    y = (y * y + c) % n
                    q = q * (x - y)
                g = gcd(q, n)
                q = 1
                k += batch
            r <<= 1
            if r > 1 << 21:
                break
        if g == n:
            # Both factors collided inside one batch: replay it step by
            # step to isolate a single factor.
            g = 1
            for _ in range(batch):
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                if g > 1:
                    break
        if 1 < g < n:
            return g
        c += 1  # unlucky polynomial; retry with the next one


def packed_brent(ns):
    """One proper factor of each composite in ns, found by a single Brent
    walk modulo the product of the moduli (CRT packing).  When a batched
    gcd exposes a factor, that modulus drops out and the walk continues
    modulo the remaining product with its anchor and block size intact,
    because the walk modulo each surviving prime factor never changed."""
    res = [None] * len(ns)
    rem = list(range(len(ns)))
    mod = 1
    for n in ns:
        mod *= n
    c = 1
    y = 2
    r = 1
    q = 1
    while rem:
        # Even with one modulus left the walk continues where it stands:
        # restarting rho from scratch would throw away every step taken
        # while the pack was full, and the survivor is usually the hardest.
        x = y
        for _ in range(r):
            y = (y * y + c) % mod
        k = 0
        while k < r and rem:
            if len(rem) == 1:
                # Plain-modulus steps are cheap enough to accumulate the
                # difference product without reducing it every step.
                batch = 16 if r - k > 16 else r - k
                for _ in range(batch):
                    y = (y * y + c) % mod
                    q = q * (x - y)
            else:
                batch = 32 if r - k > 32 else r - k
                for _ in range(batch):
                    y = (y * y + c) % mod
                    q = q * (x - y) % mod
            g = gcd(q, mod)
            q = 1
            k += batch
            if g > 1:
                still = []
                for i in rem:
                    d = gcd(g, ns[i])
                    if 1 < d < ns[i]:
                        res[i] = d
                    elif d == ns[i]:
                        # Both of its factors collided in the same batch;
                        # split this one on its own.
                        res[i] = brent(ns[i])
                    else:
                        still.append(i)
                rem = still
                if rem:
                    mod = 1
                    for i in rem:
                        mod *= ns[i]
                    x %= mod
                    y %= mod
        r <<= 1
        if r > 1 << 21:
            for i in rem:
                res[i] = brent(ns[i])
            break
    return res


def batch_gcd(ns, primorial):
    """gcd(n, primorial) for every n, via a product tree of the inputs and
    a remainder tree pushing the primorial down to each leaf."""
    if len(ns) == 1:
        return [gcd(ns[0], primorial)]
    tree = [ns]
    while len(tree[-1]) > 1:
        lvl = tree[-1]
        tree.append(
            [
                lvl[i] * lvl[i + 1] if i + 1 < len(lvl) else lvl[i]
                for i in range(0, len(lvl), 2)
            ]
        )
    rems = [primorial % tree[-1][0]]
    for lvl in reversed(tree[:-1]):
        rems = [rems[i // 2] % node for i, node in enumerate(lvl)]
    return [gcd(n, rem) for n, rem in zip(ns, rems)]


def factor_into(m, out):
    """Append the prime factors of m (m > 1, all prime factors > 1000 or
    m itself prime) to out, splitting with plain Brent when composite.
    Used for the leftover chunk of a batch gcd, whose prime factors lie
    between 1000 and 10000, so rho needs at most ~100 steps."""
    if is_prime(m):
        out.append(m)
        return
    d = brent(m)
    factor_into(d, out)
    factor_into(m // d, out)


def classify(idx, m, factors, work):
    """Route a remainder m > 1: prime factors land in factors[idx],
    composites queue in work for the packed rho rounds.  Perfect squares
    are split by isqrt first, so a squared prime never reaches rho."""
    root = isqrt(m)
    if root * root == m:
        classify(idx, root, factors, work)
        classify(idx, root, factors, work)
    elif is_prime(m):
        factors[idx].append(m)
    else:
        work.append((idx, m))


def solve(xs):
    uniq = list(dict.fromkeys(xs))  # the same X may appear more than once
    factors = [[] for _ in uniq]
    work = []
    for idx, (n, g) in enumerate(zip(uniq, batch_gcd(uniq, PRIMORIAL))):
        m = n
        if g > 1:
            # g is the squarefree product of n's prime factors <= 10000.
            gg = g
            for p in SMALL:
                if p * p > gg:
                    break
                if gg % p == 0:
                    gg //= p
                    while m % p == 0:
                        m //= p
                        factors[idx].append(p)
            else:
                # Every prime <= 1000 was tried; what is left of gg has
                # prime factors in (1000, 10000] and needs splitting.
                if gg > 1:
                    parts = []
                    factor_into(gg, parts)
                    for p in parts:
                        while m % p == 0:
                            m //= p
                            factors[idx].append(p)
                    gg = 1
            if gg > 1:
                # Trial division stopped at p*p > gg, so gg is prime.
                while m % gg == 0:
                    m //= gg
                    factors[idx].append(gg)
        if m > 1:
            classify(idx, m, factors, work)
    while work:
        # Largest first, so the hardest semiprimes share a packed walk.
        work.sort(key=lambda item: -item[1])
        next_work = []
        # Balanced packs of at most four: 3+2 beats 4+1, because a lone
        # modulus pays full plain-rho price for every step.
        packs = (len(work) + 3) // 4
        base, extra = divmod(len(work), packs)
        start = 0
        for pack in range(packs):
            size = base + (1 if pack < extra else 0)
            chunk = work[start:start + size]
            start += size
            if len(chunk) == 1:
                splits = [brent(chunk[0][1])]
            else:
                splits = packed_brent([m for _, m in chunk])
            for (idx, m), d in zip(chunk, splits):
                classify(idx, d, factors, next_work)
                classify(idx, m // d, factors, next_work)
        work = next_work
    lines = {}
    for n, fac in zip(uniq, factors):
        fac.sort()
        lines[n] = " ".join(map(str, fac))
    return [lines[x] for x in xs]


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = [f for f in os.listdir(in_dir) if f.endswith(".in")][0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    xs = nums[1:1 + nums[0]]
    out_name = name[:-3] + ".out"
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(solve(xs)) + "\n")


if __name__ == "__main__":
    main()
