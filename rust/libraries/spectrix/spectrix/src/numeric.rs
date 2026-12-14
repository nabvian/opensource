use crate::math;

pub fn linspace(start: f64, stop: f64, num: usize) -> (Vec<f64>, f64) {
    if num == 0 {
        return (Vec::new(), f64::NAN);
    }
    if num == 1 {
        return (vec![start], f64::NAN);
    }
    let div = (num - 1) as f64;
    let delta = stop - start;
    let step = delta / div;
    let mut y: Vec<f64> = if step == 0.0 {
        (0..num).map(|i| (i as f64 / div) * delta + start).collect()
    } else {
        (0..num).map(|i| i as f64 * step + start).collect()
    };
    y[num - 1] = stop;
    (y, step)
}

pub fn arange(start: f64, stop: f64, step: f64) -> Vec<f64> {
    let len = ((stop - start) / step).ceil();
    if !(len > 0.0) {
        return Vec::new();
    }
    let len = len as usize;
    if len == 1 {
        return vec![start];
    }
    let delta = (start + step) - start;
    (0..len)
        .map(|i| {
            if i == 0 {
                start
            } else {
                start + i as f64 * delta
            }
        })
        .collect()
}

pub fn sum(a: &[f64]) -> f64 {
    let n = a.len();
    if n < 8 {
        let mut res = -0.0;
        for &v in a {
            res += v;
        }
        res
    } else if n <= 128 {
        let mut r = [a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7]];
        let mut i = 8;
        while i < n - (n % 8) {
            for j in 0..8 {
                r[j] += a[i + j];
            }
            i += 8;
        }
        let mut res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        while i < n {
            res += a[i];
            i += 1;
        }
        res
    } else {
        let mut n2 = n / 2;
        n2 -= n2 % 8;
        sum(&a[..n2]) + sum(&a[n2..])
    }
}

pub fn sum_f32(a: &[f32]) -> f32 {
    let n = a.len();
    if n < 8 {
        let mut res = -0.0f32;
        for &v in a {
            res += v;
        }
        res
    } else if n <= 128 {
        let mut r = [a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7]];
        let mut i = 8;
        while i < n - (n % 8) {
            for j in 0..8 {
                r[j] += a[i + j];
            }
            i += 8;
        }
        let mut res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        while i < n {
            res += a[i];
            i += 1;
        }
        res
    } else {
        let mut n2 = n / 2;
        n2 -= n2 % 8;
        sum_f32(&a[..n2]) + sum_f32(&a[n2..])
    }
}

pub fn mean(a: &[f64]) -> f64 {
    sum(a) / a.len() as f64
}

pub fn trapz(y: &[f64], x: &[f64]) -> f64 {
    let terms: Vec<f64> = (0..y.len().saturating_sub(1))
        .map(|i| (x[i + 1] - x[i]) * (y[i + 1] + y[i]) / 2.0)
        .collect();
    sum(&terms)
}

pub fn trapz_rows(y: &[f64], rows: usize, cols: usize, x: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0; cols];
    for i in 0..rows.saturating_sub(1) {
        let d = x[i + 1] - x[i];
        for j in 0..cols {
            let term = d * (y[(i + 1) * cols + j] + y[i * cols + j]) / 2.0;
            if i == 0 {
                out[j] = term;
            } else {
                out[j] += term;
            }
        }
    }
    out
}

fn last_le(arr: &[f64], key: f64) -> usize {
    arr.partition_point(|&v| v <= key) - 1
}

pub fn np_interp(xn: f64, xp: &[f64], fp: &[f64]) -> f64 {
    let n = xp.len();
    if xn.is_nan() {
        return xn;
    }
    if xn > xp[n - 1] {
        return fp[n - 1];
    }
    if xn < xp[0] {
        return fp[0];
    }
    let j = last_le(xp, xn);
    if j >= n - 1 || xp[j] == xn {
        return fp[j];
    }
    let slope = (fp[j + 1] - fp[j]) / (xp[j + 1] - xp[j]);
    let mut r = slope * (xn - xp[j]) + fp[j];
    if r.is_nan() {
        r = slope * (xn - xp[j + 1]) + fp[j + 1];
        if r.is_nan() && fp[j] == fp[j + 1] {
            r = fp[j];
        }
    }
    r
}

pub fn interp_bounded(xn: f64, xp: &[f64], fp: &[f64]) -> f64 {
    if xn < xp[0] || xn > xp[xp.len() - 1] {
        return f64::NAN;
    }
    np_interp(xn, xp, fp)
}

pub fn log_interp(xn: f64, ln_xp: &[f64], ln_fp: &[f64]) -> f64 {
    math::exp(interp_bounded(math::ln(xn), ln_xp, ln_fp))
}

#[derive(Clone, Debug)]
pub struct LinearExtrap {
    x: Vec<f64>,
    y: Vec<f64>,
}

impl LinearExtrap {
    pub fn new(x: Vec<f64>, y: Vec<f64>) -> Self {
        Self { x, y }
    }

    pub fn eval(&self, xn: f64) -> f64 {
        let n = self.x.len();
        let idx = self.x.partition_point(|&v| v < xn).clamp(1, n - 1);
        let (lo, hi) = (idx - 1, idx);
        let (xl, xh) = (self.x[lo], self.x[hi]);
        ((xn - xl) / (xh - xl)) * self.y[hi] + ((xh - xn) / (xh - xl)) * self.y[lo]
    }
}

pub fn interp_pair(xa: f64, ya: f64, xb: f64, yb: f64, xn: f64, fill: f64) -> f64 {
    let (x0, y0, x1, y1) = if xb < xa {
        (xb, yb, xa, ya)
    } else {
        (xa, ya, xb, yb)
    };
    if xn < x0 || xn > x1 {
        return fill;
    }
    ((xn - x0) / (x1 - x0)) * y1 + ((x1 - xn) / (x1 - x0)) * y0
}

#[derive(Clone, Debug)]
pub struct QuadSpline {
    t: Vec<f64>,
    c: Vec<f64>,
    lo: f64,
    hi: f64,
}

const K: usize = 2;

fn find_interval(t: &[f64], n: usize, x: f64) -> usize {
    let mut l = K;
    while l < n && x >= t[l + 1] {
        l += 1;
    }
    l.min(n - 1)
}

fn de_boor(t: &[f64], x: f64, ell: usize) -> [f64; K + 1] {
    let mut h = [0.0; K + 1];
    let mut hh = [0.0; K + 1];
    h[0] = 1.0;
    for j in 1..=K {
        hh[..j].copy_from_slice(&h[..j]);
        h[0] = 0.0;
        for n in 1..=j {
            let ind = ell + n;
            let xb = t[ind];
            let xa = t[ind - j];
            if xb == xa {
                h[n] = 0.0;
                continue;
            }
            let w = hh[n - 1] / (xb - xa);
            h[n - 1] += w * (xb - x);
            h[n] = w * (x - xa);
        }
    }
    h
}

impl QuadSpline {
    pub fn new(x: &[f64], y: &[f64]) -> Self {
        let n = x.len();
        let mut t = vec![x[0]; K + 1];
        for i in 1..n - 2 {
            t.push((x[i + 1] + x[i]) / 2.0);
        }
        t.extend(std::iter::repeat_n(x[n - 1], K + 1));
        let mut a = vec![0.0; n * n];
        for (i, &xi) in x.iter().enumerate() {
            let l = find_interval(&t, n, xi);
            let h = de_boor(&t, xi, l);
            a[i * n + l - K..=i * n + l].copy_from_slice(&h);
        }
        let c = solve(a, y.to_vec(), n);
        Self {
            t,
            c,
            lo: x[0],
            hi: x[n - 1],
        }
    }

    pub fn eval(&self, x: f64) -> f64 {
        if !(x >= self.lo && x <= self.hi) {
            return f64::NAN;
        }
        let n = self.c.len();
        let l = find_interval(&self.t, n, x);
        let h = de_boor(&self.t, x, l);
        let mut out = 0.0;
        for (a, hv) in h.iter().enumerate() {
            out += self.c[l + a - K] * hv;
        }
        out
    }
}

fn solve(mut a: Vec<f64>, mut b: Vec<f64>, n: usize) -> Vec<f64> {
    for col in 0..n {
        let mut p = col;
        for r in col + 1..n {
            if a[r * n + col].abs() > a[p * n + col].abs() {
                p = r;
            }
        }
        if p != col {
            for j in 0..n {
                a.swap(col * n + j, p * n + j);
            }
            b.swap(col, p);
        }
        let piv = a[col * n + col];
        for r in col + 1..n {
            let f = a[r * n + col];
            if f == 0.0 {
                continue;
            }
            let l = f / piv;
            for j in col..n {
                a[r * n + j] -= l * a[col * n + j];
            }
            b[r] -= l * b[col];
        }
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = b[i];
        for j in i + 1..n {
            s -= a[i * n + j] * x[j];
        }
        x[i] = s / a[i * n + i];
    }
    x
}

pub struct Grid<'a> {
    pub data: &'a [f64],
    pub shape: &'a [usize],
}

#[derive(Clone, Copy, Debug)]
pub struct Tap {
    off: [usize; 2],
    w: [f64; 2],
    n: usize,
}

impl Grid<'_> {
    pub fn tap(&self, dim: usize, c: f64) -> Tap {
        let len = self.shape[dim];
        if !(c >= 0.0 && c <= (len - 1) as f64) {
            return Tap {
                off: [0, 0],
                w: [0.0, 0.0],
                n: 0,
            };
        }
        let stride: usize = self.shape[dim + 1..].iter().product();
        let start = math::floor(c);
        let mut x = c - start;
        x -= math::floor(x);
        let w0 = 1.0 - x;
        let w1 = 1.0 - w0;
        let base = start as usize;
        let next = if base + 1 < len { base + 1 } else { base };
        Tap {
            off: [base * stride, next * stride],
            w: [w0, w1],
            n: if w1 == 0.0 { 1 } else { 2 },
        }
    }

    pub fn eval(&self, taps: &[Tap], cval: f64) -> f64 {
        let nd = taps.len();
        if taps.iter().any(|t| t.n == 0) {
            return cval;
        }
        let mut t = 0.0;
        'corner: for corner in 0..(1usize << nd) {
            let mut idx = 0;
            let mut coeff_w = [0.0f64; 4];
            for d in 0..nd {
                let bit = (corner >> (nd - 1 - d)) & 1;
                if bit >= taps[d].n {
                    continue 'corner;
                }
                idx += taps[d].off[bit];
                coeff_w[d] = taps[d].w[bit];
            }
            let mut coeff = self.data[idx];
            for w in &coeff_w[..nd] {
                coeff *= w;
            }
            t += coeff;
        }
        t
    }

    pub fn linear(&self, coords: &[f64], cval: f64) -> f64 {
        let taps: Vec<Tap> = coords
            .iter()
            .enumerate()
            .map(|(d, &c)| self.tap(d, c))
            .collect();
        self.eval(&taps, cval)
    }
}

fn rgi_interval(g: &[f64], x: f64) -> usize {
    let n = g.len();
    if x >= g[n - 1] {
        return n - 2;
    }
    if x < g[0] {
        return 0;
    }
    last_le(g, x).min(n - 2)
}

#[derive(Clone, Debug)]
pub struct Rgi2 {
    pub g0: Vec<f64>,
    pub g1: Vec<f64>,
    pub v: Vec<f64>,
}

impl Rgi2 {
    pub fn eval(&self, a: f64, b: f64, fill: f64) -> f64 {
        if a.is_nan() || b.is_nan() {
            return f64::NAN;
        }
        let (n0, n1) = (self.g0.len(), self.g1.len());
        if a < self.g0[0] || a > self.g0[n0 - 1] || b < self.g1[0] || b > self.g1[n1 - 1] {
            return fill;
        }
        let i0 = rgi_interval(&self.g0, a);
        let i1 = rgi_interval(&self.g1, b);
        let y0 = (a - self.g0[i0]) / (self.g0[i0 + 1] - self.g0[i0]);
        let y1 = (b - self.g1[i1]) / (self.g1[i1 + 1] - self.g1[i1]);
        let v = |i: usize, j: usize| self.v[i * n1 + j];
        let mut r = 0.0;
        r += v(i0, i1) * (1.0 - y0) * (1.0 - y1);
        r += v(i0, i1 + 1) * (1.0 - y0) * y1;
        r += v(i0 + 1, i1) * y0 * (1.0 - y1);
        r += v(i0 + 1, i1 + 1) * y0 * y1;
        r
    }
}

fn bracket<F: FnMut(f64) -> f64>(f: &mut F) -> (f64, f64, f64, f64, f64, f64) {
    #[allow(clippy::approx_constant)]
    const GOLD: f64 = 1.618034;
    const SMALL: f64 = 1e-21;
    const GROW: f64 = 110.0;
    let (mut xa, mut xb) = (0.0, 1.0);
    let mut fa = f(xa);
    let mut fb = f(xb);
    if fa < fb {
        std::mem::swap(&mut xa, &mut xb);
        std::mem::swap(&mut fa, &mut fb);
    }
    let mut xc = xb + GOLD * (xb - xa);
    let mut fc = f(xc);
    let mut iter = 0;
    while fc < fb {
        let tmp1 = (xb - xa) * (fb - fc);
        let tmp2 = (xb - xc) * (fb - fa);
        let val = tmp2 - tmp1;
        let denom = if val.abs() < SMALL {
            2.0 * SMALL
        } else {
            2.0 * val
        };
        let mut w = xb - ((xb - xc) * tmp2 - (xb - xa) * tmp1) / denom;
        let wlim = xb + GROW * (xc - xb);
        if iter > 1000 {
            break;
        }
        iter += 1;
        let mut fw;
        if (w - xc) * (xb - w) > 0.0 {
            fw = f(w);
            if fw < fc {
                xa = xb;
                xb = w;
                fa = fb;
                fb = fw;
                break;
            } else if fw > fb {
                xc = w;
                fc = fw;
                break;
            }
            w = xc + GOLD * (xc - xb);
            fw = f(w);
        } else if (w - wlim) * (wlim - xc) >= 0.0 {
            w = wlim;
            fw = f(w);
        } else if (w - wlim) * (xc - w) > 0.0 {
            fw = f(w);
            if fw < fc {
                xb = xc;
                xc = w;
                w = xc + GOLD * (xc - xb);
                fb = fc;
                fc = fw;
                fw = f(w);
            }
        } else {
            w = xc + GOLD * (xc - xb);
            fw = f(w);
        }
        xa = xb;
        xb = xc;
        xc = w;
        fa = fb;
        fb = fc;
        fc = fw;
    }
    (xa, xb, xc, fa, fb, fc)
}

pub fn brent<F: FnMut(f64) -> f64>(mut f: F) -> f64 {
    const TOL: f64 = 1.48e-8;
    const MINTOL: f64 = 1.0e-11;
    const CG: f64 = 0.3819660;
    let (xa, xb, xc, _fa, fb, _fc) = bracket(&mut f);
    let (mut x, mut w, mut v) = (xb, xb, xb);
    let (mut fw, mut fv, mut fx) = (fb, fb, fb);
    let (mut a, mut b) = if xa < xc { (xa, xc) } else { (xc, xa) };
    let mut deltax: f64 = 0.0;
    let mut rat: f64 = 0.0;
    for _ in 0..500 {
        let tol1 = TOL * x.abs() + MINTOL;
        let tol2 = 2.0 * tol1;
        let xmid = 0.5 * (a + b);
        if (x - xmid).abs() < (tol2 - 0.5 * (b - a)) {
            break;
        }
        if deltax.abs() <= tol1 {
            deltax = if x >= xmid { a - x } else { b - x };
            rat = CG * deltax;
        } else {
            let tmp1 = (x - w) * (fx - fv);
            let mut tmp2 = (x - v) * (fx - fw);
            let mut p = (x - v) * tmp2 - (x - w) * tmp1;
            tmp2 = 2.0 * (tmp2 - tmp1);
            if tmp2 > 0.0 {
                p = -p;
            }
            tmp2 = tmp2.abs();
            let dx_temp = deltax;
            deltax = rat;
            if p > tmp2 * (a - x) && p < tmp2 * (b - x) && p.abs() < (0.5 * tmp2 * dx_temp).abs() {
                rat = p * 1.0 / tmp2;
                let u = x + rat;
                if (u - a) < tol2 || (b - u) < tol2 {
                    rat = if xmid - x >= 0.0 { tol1 } else { -tol1 };
                }
            } else {
                deltax = if x >= xmid { a - x } else { b - x };
                rat = CG * deltax;
            }
        }
        let u = if rat.abs() < tol1 {
            if rat >= 0.0 {
                x + tol1
            } else {
                x - tol1
            }
        } else {
            x + rat
        };
        let fu = f(u);
        if fu > fx {
            if u < x {
                a = u;
            } else {
                b = u;
            }
            if fu <= fw || w == x {
                v = w;
                w = u;
                fv = fw;
                fw = fu;
            } else if fu <= fv || v == x || v == w {
                v = u;
                fv = fu;
            }
        } else {
            if u >= x {
                a = x;
            } else {
                b = x;
            }
            v = w;
            w = x;
            x = u;
            fv = fw;
            fw = fx;
            fx = fu;
        }
    }
    x
}

fn sign(x: f64) -> f64 {
    if x > 0.0 {
        1.0
    } else if x < 0.0 {
        -1.0
    } else {
        0.0
    }
}

pub fn bounded<F: FnMut(f64) -> f64>(mut f: F, x1: f64, x2: f64) -> f64 {
    const XATOL: f64 = 1e-5;
    const MAXFUN: usize = 500;
    let sqrt_eps = math::sqrt(2.2e-16);
    let golden_mean = 0.5 * (3.0 - math::sqrt(5.0));
    let (mut a, mut b) = (x1, x2);
    let mut fulc = a + golden_mean * (b - a);
    let mut nfc = fulc;
    let mut xf = fulc;
    let mut rat = 0.0;
    let mut e: f64 = 0.0;
    let mut fx = f(xf);
    let mut num = 1;
    let mut ffulc = fx;
    let mut fnfc = fx;
    let mut xm = 0.5 * (a + b);
    let mut tol1 = sqrt_eps * xf.abs() + XATOL / 3.0;
    let mut tol2 = 2.0 * tol1;
    while (xf - xm).abs() > (tol2 - 0.5 * (b - a)) {
        let mut golden = true;
        if e.abs() > tol1 {
            golden = false;
            let mut r = (xf - nfc) * (fx - ffulc);
            let mut q = (xf - fulc) * (fx - fnfc);
            let mut p = (xf - fulc) * q - (xf - nfc) * r;
            q = 2.0 * (q - r);
            if q > 0.0 {
                p = -p;
            }
            q = q.abs();
            r = e;
            e = rat;
            if p.abs() < (0.5 * q * r).abs() && p > q * (a - xf) && p < q * (b - xf) {
                rat = (p + 0.0) / q;
                let x = xf + rat;
                if (x - a) < tol2 || (b - x) < tol2 {
                    let si = sign(xm - xf) + if xm - xf == 0.0 { 1.0 } else { 0.0 };
                    rat = tol1 * si;
                }
            } else {
                golden = true;
            }
        }
        if golden {
            e = if xf >= xm { a - xf } else { b - xf };
            rat = golden_mean * e;
        }
        let si = sign(rat) + if rat == 0.0 { 1.0 } else { 0.0 };
        let x = xf + si * rat.abs().max(tol1);
        let fu = f(x);
        num += 1;
        if fu <= fx {
            if x >= xf {
                a = xf;
            } else {
                b = xf;
            }
            fulc = nfc;
            ffulc = fnfc;
            nfc = xf;
            fnfc = fx;
            xf = x;
            fx = fu;
        } else {
            if x < xf {
                a = x;
            } else {
                b = x;
            }
            if fu <= fnfc || nfc == xf {
                fulc = nfc;
                ffulc = fnfc;
                nfc = x;
                fnfc = fu;
            } else if fu <= ffulc || fulc == xf || fulc == nfc {
                fulc = x;
                ffulc = fu;
            }
        }
        xm = 0.5 * (a + b);
        tol1 = sqrt_eps * xf.abs() + XATOL / 3.0;
        tol2 = 2.0 * tol1;
        if num >= MAXFUN {
            break;
        }
    }
    xf
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn linspace_hits_both_ends() {
        let (v, step) = linspace(0.25, 99.75, 200);
        assert_eq!(v[0], 0.25);
        assert_eq!(v[199], 99.75);
        assert_eq!(step, 0.5);
        assert_eq!(v[3], 3.0 * 0.5 + 0.25);
    }

    #[test]
    fn arange_matches_numpy_length() {
        assert_eq!(arange(0.0, 1.05, 0.1).len(), 11);
        assert_eq!(arange(0.0, 1.0, 0.25), vec![0.0, 0.25, 0.5, 0.75]);
    }

    #[test]
    fn pairwise_sum_blocks() {
        let a: Vec<f64> = (0..1000).map(|i| 1.0 / (i as f64 + 1.0)).collect();
        let mut n2 = 500;
        n2 -= n2 % 8;
        assert_eq!(sum(&a), sum(&a[..n2]) + sum(&a[n2..]));
        assert_eq!(sum(&[1.0, 2.0, 3.0]), 6.0);
        assert_eq!(sum_f32(&[0.5f32; 9]), 4.5);
    }

    #[test]
    fn np_interp_edges_and_duplicates() {
        let xp = [1.0, 2.0, 2.0, 3.0];
        let fp = [10.0, 20.0, 25.0, 30.0];
        assert_eq!(np_interp(2.0, &xp, &fp), 25.0);
        assert_eq!(np_interp(2.5, &xp, &fp), 27.5);
        assert_eq!(np_interp(3.0, &xp, &fp), 30.0);
        assert!(interp_bounded(3.5, &xp, &fp).is_nan());
        assert!(interp_bounded(0.5, &xp, &fp).is_nan());
    }

    #[test]
    fn linear_extrapolates() {
        let f = LinearExtrap::new(vec![0.0, 1.0, 2.0], vec![0.0, 2.0, 3.0]);
        assert_eq!(f.eval(0.5), 1.0);
        assert_eq!(f.eval(3.0), 4.0);
        assert_eq!(f.eval(-1.0), -2.0);
    }

    #[test]
    fn grid_constant_outside() {
        let data = [1.0, 2.0, 4.0];
        let g = Grid {
            data: &data,
            shape: &[3],
        };
        assert_eq!(g.linear(&[2.0], -9.0), 4.0);
        assert_eq!(g.linear(&[1.5], -9.0), 3.0);
        assert_eq!(g.linear(&[-0.0005], -9.0), -9.0);
        assert_eq!(g.linear(&[2.0004], -9.0), -9.0);
    }

    #[test]
    fn rgi_bilinear() {
        let r = Rgi2 {
            g0: vec![0.0, 1.0],
            g1: vec![0.0, 1.0],
            v: vec![0.0, 1.0, 2.0, 3.0],
        };
        assert_eq!(r.eval(0.5, 0.5, 0.0), 1.5);
        assert_eq!(r.eval(1.0, 1.0, 0.0), 3.0);
        assert_eq!(r.eval(1.5, 0.5, -1.0), -1.0);
    }

    #[test]
    fn quadratic_spline_reproduces_parabola() {
        let x: Vec<f64> = (0..20).map(|i| i as f64 * 0.5).collect();
        let y: Vec<f64> = x.iter().map(|v| 3.0 * v * v - v + 2.0).collect();
        let s = QuadSpline::new(&x, &y);
        for &t in &[0.0, 0.3, 4.1, 9.5] {
            assert!((s.eval(t) - (3.0 * t * t - t + 2.0)).abs() < 1e-9);
        }
        assert!(s.eval(9.6).is_nan());
    }

    #[test]
    fn minimisers_find_parabola_vertex() {
        assert!((brent(|x| (x - 3.7) * (x - 3.7)) - 3.7).abs() < 1e-7);
        assert!((bounded(|x| (x - 30.0) * (x - 30.0), 1.0, 100.0) - 30.0).abs() < 1e-4);
    }
}
