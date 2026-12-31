#!/usr/bin/env python3
"""Unit-test exact HEALPix nside=64 NESTED (ang2pix_nest) locally."""
import math

def _spread_bits(x: int) -> int:
    x = (x | (x << 8)) & 0x00FF00FF
    x = (x | (x << 4)) & 0x0F0F0F0F
    x = (x | (x << 2)) & 0x33333333
    x = (x | (x << 1)) & 0x55555555
    return x

def ang2pix_nest(nside: int, ra_deg: float, dec_deg: float) -> int:
    """Exact HEALPix NESTED ang2pix (Gorski et al. 2005) for any power-of-2 nside."""
    z = math.sin(math.radians(dec_deg))
    za = abs(z)
    phi = math.radians(ra_deg % 360.0)
    tt = phi / (0.5 * math.pi)  # in [0, 4)

    if za <= 2.0 / 3.0:
        temp1 = nside * (0.5 + tt)
        temp2 = nside * z * 0.75
        jp = int(temp1 - temp2)
        jm = int(temp1 + temp2)
        ifp = jp // nside
        ifm = jm // nside
        if ifp == ifm:
            face_num = (ifp % 4) + 4
        elif ifp < ifm:
            face_num = ifp % 4
        else:
            face_num = (ifm % 4) + 8
        ix = jm & (nside - 1)
        iy = nside - (jp & (nside - 1)) - 1
    else:
        ntt = min(int(tt), 3)
        tp = tt - ntt
        tmp = nside * math.sqrt(3.0 * (1.0 - za))
        jp = min(int(tp * tmp), nside - 1)
        jm = min(int((1.0 - tp) * tmp), nside - 1)
        if z >= 0:
            face_num = ntt
            ix = nside - jm - 1
            iy = nside - jp - 1
        else:
            face_num = ntt + 8
            ix = jp
            iy = jm

    pix_in_face = _spread_bits(ix) | (_spread_bits(iy) << 1)
    return face_num * (nside * nside) + pix_in_face

if __name__ == "__main__":
    hp = ang2pix_nest(64, 252.92687803206968, 46.536735591055674)
    print(f"Test DESI hp=10000: got {hp} -> {'PASS!' if hp == 10000 else 'FAIL'}")
    assert hp == 10000
