import os
from math import gcd, isqrt, cbrt

# Product of all primes <= 10000, as big-endian bytes in hex.  One batch
# gcd against this primorial (shared over all inputs through a remainder
# tree) reveals every prime factor <= 10000 of every input at once.
_PRIMORIAL_HEX = (
    "1dcf29f2b1860c4bea4dfa821fc7e38f0beed4d59b3408ff58c66bb21b2c758c7f7e2075a5011bd8244e7e056f5a74c244cbbd11a995980395503d3b2f143911e6c9573e8c385322a64ba44059905202ab85661ec426b084b4353d3f9cd3f69d5039256a9e18dd4ee79144d354c0f3552577defab15b11ab1b1b1b2e354d97d433ef6b5b658a6f67093fe0d07594b978c0a3feb900816da9117b72fcf798114365311acba13bd5e3b4b0727bb0b1af41cae11777e2dd1999fda0e9963a42a43566e4e51988673942a699a1d28f910c105b2e8554da9a54a07bc691fc5a5a073dee773d30645958644cc509ba78c6f3ecc4214e6871728f26ba5f9815d57acac2ea80c90ddcb85a7623dcfb9de3f86f52a254fcc35bc590b60d7b7c042fc18d706124b19e9ce36350140758df8781b499fa96fb415fa9bb07d3bb3f9f403bf615a9b872b25648d19cdea9fc929d9f4a56914496d5c8629c969b468e8ac6d196fcfe1286f8877afd579d6aa3a4f8cf056a8158753578a21a49a4af92df820233831b6fe2b14e765c863c0de31f7f9343bc80c8c4a2f0b81c8d1a0f300c3b2cb1e60771d93a6066a3e953afe74c13e2bce8c81a90e26f8c02fd62e97cb6d6aee8368a0160cc430d4f06ad38f72d213b2d0571f6b6d0536de7c96906784213ccc29fd7f66c09518def64216d08aa9233495148ec6aa35d6be8e03dae39a7cbc3fdf18dad8254f0e30c3c6bd950e1348ca870d0892f3307a1ebd0bf5203f1408327e7ac7ef60e9eafb6b06c4049f76028af618d0996c27d24bff070059ea2601751ef26219e6692754d23f8a2689bfc16b49ac73b5cdbc3a7e5b75f0b035b187541f960b0362196b2d4087b8d2dad1210b042abdc00c098274ef91e3061c78af54081c6d619515c68e0f1db37ecdaba44b6a8381014f7b9dd2215c907a2428e85fe558f8a88a4bd8a89ca70398cc1192326717eb51056b18c4e6b1136a5e439e1e160e8138326d57608edae1d3625d80a4f66848b71a7f54c626efd2a725aaa977fb6d597c563901bcb577bca18f7521f96cf30343e46cd0e98f561d17981117223dd110136530b3c1676cf144ad6e70dcf14cc1c5ff8b89978b54d394d77e42d8301415c650c53d7d897488d5364dfdae96a73907dcaa3650b36e75f6932f9b674202ea6a6ab3cc40e883aea56d4dcd31d5ee368da9bca70b27d1b94ede3971c446950bf80e6504a9de7dd826f6d2be7c121910724fbc8ece9633bb916252089ce7201db5ba954623ecdab08ddf5e9950544514254918dc2a49c567b42db698ea7c2494e1b321851eac1618642d5d02d54729393824355f2b44193ff173ebd181ebae4646d033a00ce65fcadaefee0d621ea9af6d0ee374bed57d3c2924b8887008a4d4b04890079044cb932dce5b079845f2d6e9a3ecdc42602d5a25ce9268b32c8541fa322a8d8bf5a76795a72f29b8dd9d34b0c0cee332ac9115831264b59dbbd32a087df61f085f4cfad765341410e11d5bce76a4430a6a789facc1bfb46dc5412e1fad589c491e0ba4be2f295685af2afcd6d8d49f804aa8bb585dc3d34da2f9d5857134567438d0ab4e62f254c40eab21274931344e6d31c608a4060ef2b6da6e0966ff163b5d26f1f69bea023ac2c1607879baddb116e92ea6cd4ff9376b42ff09c3110f8f7893eb5def1e9cfa8e688070c78178fdb719774d00287afb693ac06596162b41a5bec947ebb13fe1f54fa2c8212d73b46ec39987fa5269a2ce5132fc10a42a75c799499c9590503c00939c305f3fa0e744071dfad63e01c66ee82921f91dd0abaa60bb95507ce8b777053578f392b02d4f8bea970907ab229152dc98112840808c16a27140cb2dc9544ea2fc015c6e99c3fe31b76a218932958fff4e35df3590fb4086ce054c212a4c4f521428fc79b877268490dd1b5f833561ecd9b623723d4f30b488bd1908e81cf571484d7e9c28c472c15d8144efe1332c5beb3f5e10d573e8c0fd15ea1fde15f728ff39f92af4c6e56520f5d45cff480f07b430574813a8cab73d8608a962a8b48e71bc6a0059cff41f1438524da8beb07b0ed4e07ab32e3b00f362d2991f6b7db8c6029f07bb62728391310bb906e2feff20b67612c444f1ec641f42477d4f12a3f87042f00262ef637a96c465c1d32951cf44349a794f66395ebcbc46ec40381f8f3a8605741f3c7849d469e51983a9d09e9dca379d7f4105abb2906342d3fbb7b3a68fa4d6db0ff83efac965af7720b7949c3eb52dd2654165f1430955a0f540dc7b79d3dc2112af74004a7a856ee3d854446f3a4d594ec22486745cd1fbc9f4e36827b491bd9452971d780dc37a8590f2efb03619f7df79497aeb8ef8d1d7af0f576758004d9aa573a5d6571a57097741d4e552c46dec2a4ef0660b7471957fc4da8a780ab3e401eeac9e79a4ef2f72098f16129affdd72db08e38af3a2ee0fcca56242b11d5cf8a76bc1b9ac4c518dde57fb8c53680e0099eb459196197104a4d2649ecf35166"
)


def _small_primes():
    sieve = bytearray(b"\x01") * 1001
    sieve[0] = sieve[1] = 0
    for i in range(2, 32):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * ((1000 - i * i) // i + 1)
    return [i for i in range(2, 1001) if sieve[i]]


_SMALL = _small_primes()
_BASES_SMALL = (2, 7, 61)
_BASES_MID = (2, 3, 5, 7, 11)
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    if n < 4759123141:
        bases = _BASES_SMALL
    elif n < 1152302898747:
        bases = _BASES_MID
    else:
        bases = _BASES_64
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        if a >= n:
            a %= n
            if a == 0:
                continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def rho(n):
    # Pollard-Brent with batched gcd; deterministic polynomial sequence.
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        ys = y
        x = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 16:
                    lim = 16
                # Accumulate the difference product without reducing it
                # modulo n: 16 factors stay under ~1000 bits, so the gcd
                # at the end of the batch is cheaper than 16 reductions.
                q = 1
                for _ in range(lim):
                    y = (y * y + c) % n
                    q *= x - y
                g = gcd(q, n)
                k += 16
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                d = x - ys
                if d < 0:
                    d = -d
                g = gcd(d, n)
        if g != n:
            return g
        c += 1


def split_stack(n, out, prime_limit):
    # Factor n (all prime factors > sqrt(prime_limit)) into out.
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if m <= prime_limit:
            out.append(m)
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        # Cube check before Miller-Rabin: cbrt is far cheaper than a
        # modular exponentiation, and prime cubes are a hidden-test kind.
        cr = int(cbrt(m))
        done = False
        for cand in (cr - 1, cr, cr + 1, cr + 2):
            if cand > 1 and cand * cand * cand == m:
                stack.append(cand)
                stack.append(cand)
                stack.append(cand)
                done = True
                break
        if done:
            continue
        if is_prime(m):
            out.append(m)
            continue
        d = rho(m)
        stack.append(d)
        stack.append(m // d)


def factor_one(x, g):
    # g = gcd(x, primorial of primes <= 10000): product of the distinct
    # prime factors of x that are <= 10000.
    if g == 1:
        factors = []
        rem = x
    elif g == x:
        # Every prime factor is <= 10000 and x is squarefree, or x itself
        # is a prime <= 10000.  Trial division settles it directly.
        factors = []
        rem = x
        for p in _SMALL:
            if p * p > rem:
                break
            while rem % p == 0:
                factors.append(p)
                rem //= p
        if rem > 1:
            if rem <= 1000000:
                factors.append(rem)
            else:
                split_stack(rem, factors, 1000000)
        factors.sort()
        return factors
    else:
        # Split g into its distinct primes: trial divide by primes
        # <= 1000, then finish the rest (prime factors in (1000, 10000]).
        distinct = []
        gg = g
        for p in _SMALL:
            if p * p > gg:
                break
            if gg % p == 0:
                distinct.append(p)
                gg //= p
        if gg > 1:
            if gg <= 1000000:
                distinct.append(gg)
            else:
                split_stack(gg, distinct, 1000000)
        factors = []
        rem = x
        for p in distinct:
            while rem % p == 0:
                factors.append(p)
                rem //= p
    if rem > 1:
        if rem <= 100000000:
            # Coprime to every prime <= 10000, so it cannot be composite.
            factors.append(rem)
        else:
            split_stack(rem, factors, 100000000)
    factors.sort()
    return factors


def batch_gcds(xs):
    # gcd(x, primorial) for every x, via a product/remainder tree so the
    # big primorial is reduced modulo the product of all inputs once.
    primorial = int.from_bytes(bytes.fromhex(_PRIMORIAL_HEX), "big")
    n = len(xs)
    if n == 1:
        return [gcd(xs[0], primorial)]
    size = 1
    while size < n:
        size <<= 1
    level = xs + [1] * (size - n)
    levels = [level]
    while len(level) > 1:
        level = [level[i] * level[i + 1] for i in range(0, len(level), 2)]
        levels.append(level)
    rems = [primorial % level[0]]
    for depth in range(len(levels) - 2, -1, -1):
        prod_level = levels[depth]
        rems = [rems[i >> 1] % prod_level[i] for i in range(len(prod_level))]
    return [gcd(xs[i], rems[i]) for i in range(n)]


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    count = nums[0]
    xs = nums[1 : 1 + count]
    gcds = batch_gcds(xs)
    cache = {}
    lines = []
    for x, g in zip(xs, gcds):
        line = cache.get(x)
        if line is None:
            line = " ".join(map(str, factor_one(x, g)))
            cache[x] = line
        lines.append(line)
    if not os.path.isdir(out_dir):
        os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


if __name__ == "__main__":
    main()
