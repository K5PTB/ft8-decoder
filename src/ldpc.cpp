// (174,91) LDPC: see ldpc.h. The algorithms follow WSJT-X 3.0.2 (GPL-3.0); WSJT-X and its modes are Copyright (C)
// 2001-2026 by Joseph Taylor, K1JT, and other members of the WSJT Development Group.
#include "fastmath.h"
#include "ldpc.h"

#include "code174_tables.h"

#include <bit>
#include <algorithm>
#include <cmath>
#include <numeric>

namespace dec {
namespace {

struct V3 {   // 174 bits
    uint64_t w[3] = {0, 0, 0};
    bool get(int i) const { return (w[i >> 6] >> (i & 63)) & 1; }
    void set(int i) { w[i >> 6] |= uint64_t(1) << (i & 63); }
    void flip(int i) { w[i >> 6] ^= uint64_t(1) << (i & 63); }
    V3 operator^(const V3& o) const { return {{w[0] ^ o.w[0], w[1] ^ o.w[1], w[2] ^ o.w[2]}}; }
    V3 operator&(const V3& o) const { return {{w[0] & o.w[0], w[1] & o.w[1], w[2] & o.w[2]}}; }
    V3& operator^=(const V3& o) { w[0] ^= o.w[0]; w[1] ^= o.w[1]; w[2] ^= o.w[2]; return *this; }
    int count() const { return std::popcount(w[0]) + std::popcount(w[1]) + std::popcount(w[2]); }
};

struct V2 {   // 91 bits
    uint64_t w[2] = {0, 0};
    bool get(int i) const { return (w[i >> 6] >> (i & 63)) & 1; }
    void set(int i) { w[i >> 6] |= uint64_t(1) << (i & 63); }
    void clear(int i) { w[i >> 6] &= ~(uint64_t(1) << (i & 63)); }
    V2& operator^=(const V2& o) { w[0] ^= o.w[0]; w[1] ^= o.w[1]; return *this; }
    V2 operator&(const V2& o) const { return {{w[0] & o.w[0], w[1] & o.w[1]}}; }
    bool odd() const { return (std::popcount(w[0]) + std::popcount(w[1])) & 1; }
};

struct Tables {
    V2 parity[kM];               // parity bit j = sum of the information bits in parity[j]
    int nm[kM][7];               // bits of each check
    int nrw[kM];
    int mn[kN][3];               // checks of each bit
    int posInCheck[kN][3];       // where the bit sits in that check
    int checkSlot[kM][7];        // for each check entry, which of the bit's three checks it is
    V2 genCol[kN];               // generator columns over the 91 information bits (CRC bits free)
    Tables()
    {
        auto hexBit = [](const char* s, int i) {
            const char c = s[i / 4];
            const int v = c <= '9' ? c - '0' : c - 'a' + 10;
            return (v >> (3 - i % 4)) & 1;
        };
        for (int j = 0; j < kM; ++j)
            for (int i = 0; i < kK; ++i)
                if (hexBit(kParityRows[j], i)) parity[j].set(i);
        int fill[kN] = {};
        for (int j = 0; j < kM; ++j) {
            nrw[j] = 0;
            for (int r = 0; r < 7; ++r) {
                nm[j][r] = kBitsOfCheck[j][r];
                if (nm[j][r] < 0) continue;
                ++nrw[j];
                const int b = nm[j][r];
                mn[b][fill[b]] = j;
                posInCheck[b][fill[b]] = r;
                checkSlot[j][r] = fill[b];
                ++fill[b];
            }
        }
        for (int i = 0; i < kK; ++i) genCol[i].set(i);
        for (int j = 0; j < kM; ++j) genCol[kK + j] = parity[j];
    }
};

const Tables& T()
{
    static const Tables t;
    return t;
}

float platanh(float x)   // WSJT-X's piecewise-linear atanh (lib/platanh.f90)
{
    const float z = std::fabs(x), s = x < 0 ? -1.f : 1.f;
    if (z <= 0.664f) return x / 0.83f;
    if (z <= 0.9217f) return s * (z - 0.4064f) / 0.322f;
    if (z <= 0.9951f) return s * (z - 0.8378f) / 0.0524f;
    if (z <= 0.9998f) return s * (z - 0.9914f) / 0.0012f;
    return s * 7.0f;
}

}  // namespace

uint16_t crc14(const uint8_t* msg77)
{
    uint32_t reg = 0;
    for (int i = 0; i < 96; ++i) {
        const uint32_t b = i < 77 ? (msg77[i] & 1) : 0;
        reg = (reg << 1) | b;
        if (reg & 0x4000) reg ^= 0x6757;
    }
    return uint16_t(reg & 0x3fff);
}

bool crcOk(const uint8_t* cw91)
{
    const uint16_t c = crc14(cw91);
    for (int i = 0; i < 14; ++i)
        if (((c >> (13 - i)) & 1) != (cw91[77 + i] & 1)) return false;
    return true;
}

Bits174 encode(const uint8_t* msg77)
{
    Bits174 cw{};
    for (int i = 0; i < 77; ++i) cw[i] = msg77[i] & 1;
    const uint16_t c = crc14(msg77);
    for (int i = 0; i < 14; ++i) cw[77 + i] = (c >> (13 - i)) & 1;
    V2 info;
    for (int i = 0; i < kK; ++i)
        if (cw[i]) info.set(i);
    for (int j = 0; j < kM; ++j) cw[kK + j] = (T().parity[j] & info).odd();
    return cw;
}

DecodeResult osd174(const Llr& llr, const uint8_t* apmask, int depth)
{
    const Tables& t = T();
    DecodeResult res;
    int idx[kN];
    std::iota(idx, idx + kN, 0);
    std::stable_sort(idx, idx + kN, [&](int a, int b) { return std::fabs(llr[a]) > std::fabs(llr[b]); });
    V2 col[kN];
    for (int i = 0; i < kN; ++i) col[i] = t.genCol[idx[i]];
    // Gaussian elimination: the most reliable independent positions become the information set.
    for (int id = 0; id < kK; ++id) {
        const int lim = std::min(kK + 20, kN);
        for (int ic = id; ic < lim; ++ic) {
            if (!col[ic].get(id)) continue;
            if (ic != id) {
                std::swap(col[id], col[ic]);
                std::swap(idx[id], idx[ic]);
            }
            V2 mask = col[id];
            mask.clear(id);
            for (int c = 0; c < kN; ++c)
                if (col[c].get(id)) col[c] ^= mask;
            break;
        }
    }
    // Rows of the reordered generator, and the received word in that order.
    V3 row[kK];
    for (int c = 0; c < kN; ++c)
        for (int i = 0; i < kK; ++i)
            if (col[c].get(i)) row[i].set(c);
    float absrx[kN];
    V3 hd, apm, parityMask, ntMask;
    for (int i = 0; i < kN; ++i) {
        absrx[i] = std::fabs(llr[idx[i]]);
        if (llr[idx[i]] >= 0) hd.set(i);
        if (apmask && apmask[idx[i]]) apm.set(i);
        if (i >= kK) parityMask.set(i);
        if (i >= kK && i < kK + 40) ntMask.set(i);
    }
    auto weight = [&](const V3& v) {
        float s = 0;
        for (int k = 0; k < 3; ++k)
            for (uint64_t w = v.w[k]; w; w &= w - 1) s += absrx[k * 64 + std::countr_zero(w)];
        return s;
    };
    V3 c0;
    for (int i = 0; i < kK; ++i)
        if (hd.get(i)) c0 ^= row[i];
    V3 best = c0;
    float dmin = weight(c0 ^ hd);
    int nhard = (c0 ^ hd).count();
    if (depth >= 1) {
        const bool pairs = depth >= 2;
        const int ntheta = depth >= 2 ? 10 : 12;
        for (int f = kK - 1; f >= 0; --f) {
            if (apm.get(f)) continue;
            const V3 ce1 = c0 ^ row[f];
            const V3 e2sub = (ce1 ^ hd) & parityMask;
            const float d1 = absrx[f];
            if ((e2sub & ntMask).count() + 1 <= ntheta) {
                const float dd = d1 + weight(e2sub);
                if (dd < dmin) { dmin = dd; best = ce1; nhard = (ce1 ^ hd).count(); }
            }
            if (!pairs) continue;
            for (int n1 = f - 1; n1 >= 0; --n1) {
                if (apm.get(n1)) continue;
                const V3 e2 = e2sub ^ (row[n1] & parityMask);
                if ((e2 & ntMask).count() + 2 > ntheta) continue;
                const V3 ce = ce1 ^ row[n1];
                const float dd = d1 + (ce.get(n1) != hd.get(n1) ? absrx[n1] : 0.f) + weight(e2);
                if (dd < dmin) { dmin = dd; best = ce; nhard = (ce ^ hd).count(); }
            }
        }
    }
    if (depth >= 3) {
        // Beyond WSJT-X's depth: every triple of flips in the information set, screened on the 40 most reliable parity bits.
        const int ntheta3 = 13;
        for (int f = kK - 1; f >= 2; --f) {
            if (apm.get(f)) continue;
            const V3 e1 = (c0 ^ row[f] ^ hd) & parityMask;
            for (int j = f - 1; j >= 1; --j) {
                if (apm.get(j)) continue;
                const V3 e2 = e1 ^ (row[j] & parityMask);
                const float d2 = absrx[f] + absrx[j];
                if (d2 >= dmin) continue;
                for (int k = j - 1; k >= 0; --k) {
                    if (apm.get(k)) continue;
                    const V3 e3 = e2 ^ (row[k] & parityMask);
                    if ((e3 & ntMask).count() + 3 > ntheta3) continue;
                    const float dd = d2 + absrx[k] + weight(e3);
                    if (dd < dmin) {
                        dmin = dd;
                        best = c0 ^ row[f] ^ row[j] ^ row[k];
                        nhard = (best ^ hd).count();
                    }
                }
            }
        }
    }
    for (int i = 0; i < kN; ++i) res.cw[idx[i]] = best.get(i);
    res.hardErrors = crcOk(res.cw.data()) ? nhard : -nhard;
    res.ok = res.hardErrors > 0;
    res.dmin = dmin;
    res.how = 2;
    return res;
}

bool bpSoft(const Llr& llr, int iterations, Llr& out, Bits174& cw)
{
    const Tables& t = T();
    float tov[kN][3] = {}, th[kM][7] = {};
    for (int iter = 0;; ++iter) {
        for (int i = 0; i < kN; ++i) {
            out[i] = llr[i] + tov[i][0] + tov[i][1] + tov[i][2];
            cw[i] = out[i] > 0;
        }
        bool good = true;
        for (int j = 0; j < kM && good; ++j) {
            int s = 0;
            for (int r = 0; r < t.nrw[j]; ++r) s += cw[t.nm[j][r]];
            good = !(s & 1);
        }
        if (good) return crcOk(cw.data());
        if (iter == iterations) return false;
        for (int j = 0; j < kM; ++j)
            for (int r = 0; r < t.nrw[j]; ++r) {
                const int b = t.nm[j][r];
                th[j][r] = fastTanh(-(out[b] - tov[b][t.checkSlot[j][r]]) / 2);
            }
        for (int b = 0; b < kN; ++b)
            for (int q = 0; q < 3; ++q) {
                const int j = t.mn[b][q], me = t.posInCheck[b][q];
                float p = 1;
                for (int r = 0; r < t.nrw[j]; ++r)
                    if (r != me) p *= th[j][r];
                tov[b][q] = 2 * platanh(-p);
            }
    }
}

DecodeResult decode174(const Llr& llr, const uint8_t* apmask, const DecodeOptions& opt)
{
    const Tables& t = T();
    DecodeResult res;
    const int maxosd = std::min(opt.maxOsd, 3);
    int nosd = maxosd == 0 ? 1 : std::max(maxosd, 0);
    std::array<Llr, 3> zsave{};
    int saved = 0;
    if (maxosd == 0) { zsave[0] = llr; saved = 1; }
    float tov[kN][3] = {};
    float toc[kM][7] = {};
    float th[kM][7] = {};
    Llr zn{}, zsum{};
    Bits174 cw{};
    int ncnt = 0, nclast = 0;
    auto finish = [&](const Bits174& c, int how) {
        res.ok = true;
        res.cw = c;
        res.how = how;
        res.dmin = 0;
        for (int i = 0; i < kN; ++i)
            if ((llr[i] >= 0) != (c[i] == 1)) res.dmin += std::fabs(llr[i]);
    };
    for (int j = 0; j < kM; ++j)
        for (int r = 0; r < t.nrw[j]; ++r) toc[j][r] = llr[t.nm[j][r]];
    for (int iter = 0; iter <= opt.maxIterations; ++iter) {
        for (int i = 0; i < kN; ++i)
            zn[i] = (apmask && apmask[i] == 1) ? llr[i] : llr[i] + tov[i][0] + tov[i][1] + tov[i][2];
        for (int i = 0; i < kN; ++i) zsum[i] += zn[i];
        if (iter > 0 && iter <= maxosd) { zsave[iter - 1] = zsum; saved = iter; }
        for (int i = 0; i < kN; ++i) cw[i] = zn[i] > 0;
        int ncheck = 0;
        for (int j = 0; j < kM; ++j) {
            int s = 0;
            for (int r = 0; r < t.nrw[j]; ++r) s += cw[t.nm[j][r]];
            ncheck += s & 1;
        }
        if (ncheck == 0 && crcOk(cw.data())) {
            int nh = 0;
            for (int i = 0; i < kN; ++i)
                if ((2 * cw[i] - 1) * llr[i] < 0) ++nh;
            finish(cw, 1);
            res.hardErrors = nh;
            return res;
        }
        if (iter > 0) {
            ncnt = ncheck - nclast < 0 ? 0 : ncnt + 1;
            if (ncnt >= 5 && iter >= 10 && ncheck > 15) break;
        }
        nclast = ncheck;
        for (int j = 0; j < kM; ++j)
            for (int r = 0; r < t.nrw[j]; ++r) {
                const int b = t.nm[j][r];
                toc[j][r] = zn[b] - tov[b][t.checkSlot[j][r]];
                th[j][r] = fastTanh(-toc[j][r] / 2);
            }
        for (int b = 0; b < kN; ++b)
            for (int q = 0; q < 3; ++q) {
                const int j = t.mn[b][q], me = t.posInCheck[b][q];
                float p = 1;
                for (int r = 0; r < t.nrw[j]; ++r)
                    if (r != me) p *= th[j][r];
                tov[b][q] = 2 * platanh(-p);
            }
    }
    nosd = std::min(nosd, saved);
    for (int i = 0; i < nosd; ++i) {
        DecodeResult o = osd174(zsave[i], apmask, opt.osdDepth);
        if (o.hardErrors > 0) {
            finish(o.cw, 2);
            res.hardErrors = o.hardErrors;
            return res;
        }
    }
    res.ok = false;
    return res;
}

}  // namespace dec
