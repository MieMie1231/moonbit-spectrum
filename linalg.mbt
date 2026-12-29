///|
let pi : Double = @math.PI

///|
let two_pi : Double = 2.0 * @math.PI

///|
/// Lanczos approximation of `ln(Gamma(z))` for `z > 0` (accurate to `< 2e-15`).
fn ln_gamma(z : Double) -> Double {
  // Godfrey / Lanczos g=7, n=9 coefficients
  let coeffs : Array[Double] = [
    0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313,
    -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6,
    1.5056327351493116e-7,
  ]
  if z < 0.5 {
    // Reflection formula: Gamma(z) * Gamma(1 - z) = pi / sin(pi * z)
    @math.ln(pi / @math.sin(pi * z)) - ln_gamma(1.0 - z)
  } else {
    let zm = z - 1.0
    let mut x = coeffs[0]
    for i = 1; i < coeffs.length(); i = i + 1 {
      x = x + coeffs[i] / (zm + i.to_double())
    }
    let t = zm + 7.5
    0.5 * @math.ln(two_pi) + (zm + 0.5) * @math.ln(t) - t + @math.ln(x)
  }
}

///|
/// Smallest power of two `>= n` (returns 1 if `n <= 1`).
fn next_power_of_two(n : Int32) -> Int32 {
  let mut p = 1
  while p < n {
    p = p * 2
  }
  p
}

///|
fn is_power_of_two(n : Int32) -> Bool {
  n > 0 && (n & (n - 1)) == 0
}

///|
/// In-place iterative Cooley-Tukey Radix-2 FFT on parallel `(re, im)` arrays.
fn fft_radix2_inplace(
  re : Array[Double],
  im : Array[Double],
  inverse : Bool,
) -> Result[Unit, SpectrumError] {
  let n = re.length()
  if n != im.length() || !is_power_of_two(n) {
    return Err(
      InvalidInput("fft_radix2 requires equal power-of-two array lengths"),
    )
  }
  if n <= 1 {
    return Ok(())
  }
  // Bit-reversal permutation
  let mut j = 0
  for i = 1; i < n; i = i + 1 {
    let mut bit = n >> 1
    while (j & bit) != 0 {
      j = j ^ bit
      bit = bit >> 1
    }
    j = j ^ bit
    if i < j {
      let tr = re[i]
      re[i] = re[j]
      re[j] = tr
      let ti = im[i]
      im[i] = im[j]
      im[j] = ti
    }
  }
  // Butterfly stages
  let sign = if inverse { 1.0 } else { -1.0 }
  let mut len = 2
  while len <= n {
    let half = len >> 1
    let ang = sign * two_pi / len.to_double()
    let wlen_re = @math.cos(ang)
    let wlen_im = @math.sin(ang)
    let mut i = 0
    while i < n {
      let mut w_re = 1.0
      let mut w_im = 0.0
      for k = 0; k < half; k = k + 1 {
        let u_re = re[i + k]
        let u_im = im[i + k]
        let v_re = re[i + k + half] * w_re - im[i + k + half] * w_im
        let v_im = re[i + k + half] * w_im + im[i + k + half] * w_re
        re[i + k] = u_re + v_re
        im[i + k] = u_im + v_im
        re[i + k + half] = u_re - v_re
        im[i + k + half] = u_im - v_im
        let next_re = w_re * wlen_re - w_im * wlen_im
        let next_im = w_re * wlen_im + w_im * wlen_re
        w_re = next_re
        w_im = next_im
      }
      i = i + len
    }
    len = len << 1
  }
  if inverse {
    let inv_n = 1.0 / n.to_double()
    for i = 0; i < n; i = i + 1 {
      re[i] = re[i] * inv_n
      im[i] = im[i] * inv_n
    }
  }
  Ok(())
}

///|
/// Compute length-`nfft` DFT of a real sequence `x` (zero-padded or truncated to `nfft`).
/// Uses Radix-2 FFT when `nfft` is a power of two, and direct exact DFT otherwise.
fn dft_real(
  x : Array[Double],
  nfft : Int32,
) -> Result[Array[Complex], SpectrumError] {
  if nfft <= 0 {
    return Err(InvalidInput("nfft must be positive"))
  }
  let m = if x.length() < nfft { x.length() } else { nfft }
  if is_power_of_two(nfft) {
    let re = Array::make(nfft, 0.0)
    let im = Array::make(nfft, 0.0)
    for i = 0; i < m; i = i + 1 {
      re[i] = x[i]
    }
    match fft_radix2_inplace(re, im, false) {
      Err(e) => Err(e)
      Ok(_) => {
        let out : Array[Complex] = Array::makei(nfft, fn(k) {
          Complex::new(re[k], im[k])
        })
        Ok(out)
      }
    }
  } else {
    let out : Array[Complex] = []
    let inv_n = two_pi / nfft.to_double()
    for k = 0; k < nfft; k = k + 1 {
      let mut sr = 0.0
      let mut si = 0.0
      let base = inv_n * k.to_double()
      for n = 0; n < m; n = n + 1 {
        let ang = base * n.to_double()
        sr = sr + x[n] * @math.cos(ang)
        si = si - x[n] * @math.sin(ang)
      }
      out.push(Complex::new(sr, si))
    }
    Ok(out)
  }
}

///|
/// Dense real linear solver `A * x = b` using Gaussian elimination with partial pivoting.
fn solve_real_linear(
  a_in : Array[Array[Double]],
  b_in : Array[Double],
) -> Result[Array[Double], SpectrumError] {
  let n = b_in.length()
  if n == 0 || a_in.length() != n {
    return Err(InvalidInput("incompatible linear system dimensions"))
  }
  let a : Array[Array[Double]] = Array::makei(n, fn(i) { a_in[i].copy() })
  let b = b_in.copy()
  for k = 0; k < n; k = k + 1 {
    if a[k].length() != n {
      return Err(InvalidInput("matrix must be square"))
    }
    let mut piv = k
    let mut max_val = a[k][k].abs()
    for i = k + 1; i < n; i = i + 1 {
      let v = a[i][k].abs()
      if v > max_val {
        max_val = v
        piv = i
      }
    }
    if max_val <= 1.0e-15 {
      return Err(NumericalError("singular or ill-conditioned linear system"))
    }
    if piv != k {
      let tmp_row = a[k]
      a[k] = a[piv]
      a[piv] = tmp_row
      let tb = b[k]
      b[k] = b[piv]
      b[piv] = tb
    }
    let diag = a[k][k]
    for i = k + 1; i < n; i = i + 1 {
      let factor = a[i][k] / diag
      a[i][k] = 0.0
      for j = k + 1; j < n; j = j + 1 {
        a[i][j] = a[i][j] - factor * a[k][j]
      }
      b[i] = b[i] - factor * b[k]
    }
  }
  let x = Array::make(n, 0.0)
  let mut i = n - 1
  while i >= 0 {
    let mut sum = b[i]
    for j = i + 1; j < n; j = j + 1 {
      sum = sum - a[i][j] * x[j]
    }
    let diag = a[i][i]
    if diag.abs() <= 1.0e-15 {
      return Err(NumericalError("zero pivot during back substitution"))
    }
    x[i] = sum / diag
    i = i - 1
  }
  Ok(x)
}

///|
/// Overdetermined real least squares `min ||A * x - b||_2` via Householder QR.
fn solve_real_ls_qr(
  a_in : Array[Array[Double]],
  b_in : Array[Double],
) -> Result[Array[Double], SpectrumError] {
  let m = a_in.length()
  if m == 0 || b_in.length() != m {
    return Err(InvalidInput("incompatible least-squares dimensions"))
  }
  let n = a_in[0].length()
  if n == 0 || m < n {
    return Err(InvalidInput("least-squares requires rows >= cols > 0"))
  }
  let r : Array[Array[Double]] = Array::makei(m, fn(i) { a_in[i].copy() })
  let rhs = b_in.copy()
  for k = 0; k < n; k = k + 1 {
    let mut norm2 = 0.0
    for i = k; i < m; i = i + 1 {
      norm2 = norm2 + r[i][k] * r[i][k]
    }
    let norm = norm2.sqrt()
    if norm <= 1.0e-15 {
      return Err(NumericalError("rank-deficient real least-squares matrix"))
    }
    let alpha = if r[k][k] >= 0.0 { -norm } else { norm }
    let v0 = r[k][k] - alpha
    let v = Array::make(m - k, 0.0)
    v[0] = v0
    let mut vnorm2 = v0 * v0
    for i = k + 1; i < m; i = i + 1 {
      v[i - k] = r[i][k]
      vnorm2 = vnorm2 + r[i][k] * r[i][k]
    }
    if vnorm2 <= 1.0e-30 {
      continue
    }
    let beta = 2.0 / vnorm2
    // Apply reflector to columns k..n-1 of R
    for j = k; j < n; j = j + 1 {
      let mut dot = 0.0
      for i = k; i < m; i = i + 1 {
        dot = dot + v[i - k] * r[i][j]
      }
      let scale = beta * dot
      for i = k; i < m; i = i + 1 {
        r[i][j] = r[i][j] - scale * v[i - k]
      }
    }
    // Apply reflector to rhs
    let mut bdot = 0.0
    for i = k; i < m; i = i + 1 {
      bdot = bdot + v[i - k] * rhs[i]
    }
    let bscale = beta * bdot
    for i = k; i < m; i = i + 1 {
      rhs[i] = rhs[i] - bscale * v[i - k]
    }
  }
  let x = Array::make(n, 0.0)
  let mut i = n - 1
  while i >= 0 {
    let mut sum = rhs[i]
    for j = i + 1; j < n; j = j + 1 {
      sum = sum - r[i][j] * x[j]
    }
    if r[i][i].abs() <= 1.0e-14 {
      return Err(
        NumericalError("rank-deficient upper triangular factor in real QR"),
      )
    }
    x[i] = sum / r[i][i]
    i = i - 1
  }
  Ok(x)
}

///|
/// Overdetermined complex least squares `min ||A * x - b||_2` via complex Householder QR.
fn solve_complex_ls_qr(
  a_in : Array[Array[Complex]],
  b_in : Array[Complex],
) -> Result[Array[Complex], SpectrumError] {
  let m = a_in.length()
  if m == 0 || b_in.length() != m {
    return Err(InvalidInput("incompatible complex least-squares dimensions"))
  }
  let n = a_in[0].length()
  if n == 0 || m < n {
    return Err(InvalidInput("complex least-squares requires rows >= cols > 0"))
  }
  let r : Array[Array[Complex]] = Array::makei(m, fn(i) { a_in[i].copy() })
  let rhs = b_in.copy()
  for k = 0; k < n; k = k + 1 {
    let mut norm2 = 0.0
    for i = k; i < m; i = i + 1 {
      norm2 = norm2 + r[i][k].norm2()
    }
    let norm = norm2.sqrt()
    if norm <= 1.0e-15 {
      return Err(NumericalError("rank-deficient complex least-squares matrix"))
    }
    let rkk = r[k][k]
    let rkk_abs = rkk.abs()
    // Phase-aligned alpha = -exp(i*arg(rkk)) * norm
    let alpha = if rkk_abs == 0.0 {
      Complex::new(-norm, 0.0)
    } else {
      Complex::new(-rkk.re / rkk_abs * norm, -rkk.im / rkk_abs * norm)
    }
    let v : Array[Complex] = Array::make(m - k, Complex::new(0.0, 0.0))
    v[0] = rkk.sub(alpha)
    let mut vnorm2 = v[0].norm2()
    for i = k + 1; i < m; i = i + 1 {
      v[i - k] = r[i][k]
      vnorm2 = vnorm2 + v[i - k].norm2()
    }
    if vnorm2 <= 1.0e-30 {
      continue
    }
    let beta = 2.0 / vnorm2
    for j = k; j < n; j = j + 1 {
      let mut dot = Complex::new(0.0, 0.0)
      for i = k; i < m; i = i + 1 {
        dot = dot.add(v[i - k].conj().mul(r[i][j]))
      }
      let scale = Complex::new(dot.re * beta, dot.im * beta)
      for i = k; i < m; i = i + 1 {
        r[i][j] = r[i][j].sub(v[i - k].mul(scale))
      }
    }
    let mut bdot = Complex::new(0.0, 0.0)
    for i = k; i < m; i = i + 1 {
      bdot = bdot.add(v[i - k].conj().mul(rhs[i]))
    }
    let bscale = Complex::new(bdot.re * beta, bdot.im * beta)
    for i = k; i < m; i = i + 1 {
      rhs[i] = rhs[i].sub(v[i - k].mul(bscale))
    }
  }
  let x = Array::make(n, Complex::new(0.0, 0.0))
  let mut i = n - 1
  while i >= 0 {
    let mut sum = rhs[i]
    for j = i + 1; j < n; j = j + 1 {
      sum = sum.sub(r[i][j].mul(x[j]))
    }
    match sum.div(r[i][i]) {
      Err(e) => return Err(e)
      Ok(val) => x[i] = val
    }
    i = i - 1
  }
  Ok(x)
}

///|
/// Sturm sequence count: number of eigenvalues of symmetric tridiagonal `(diag, offdiag)`
/// strictly less than `shift`.
fn sturm_count_below(
  diag : Array[Double],
  offdiag : Array[Double],
  shift : Double,
) -> Int32 {
  let n = diag.length()
  let mut count = 0
  let mut q = diag[0] - shift
  if q < 0.0 {
    count = count + 1
  }
  for i = 1; i < n; i = i + 1 {
    let denom = if q == 0.0 { 1.0e-300 } else { q }
    let e = offdiag[i - 1]
    q = diag[i] - shift - e * e / denom
    if q < 0.0 {
      count = count + 1
    }
  }
  count
}

///|
/// Compute the `k` largest eigenvalues of a symmetric tridiagonal matrix `(diag, offdiag)`
/// in descending order via Gershgorin bounds + Sturm sequence bisection.
fn tridiag_largest_eigenvalues(
  diag : Array[Double],
  offdiag : Array[Double],
  k : Int32,
) -> Result[Array[Double], SpectrumError] {
  let n = diag.length()
  if n == 0 || offdiag.length() != n - 1 || k <= 0 || k > n {
    return Err(InvalidInput("invalid tridiagonal eigenvalue dimensions"))
  }
  // Gershgorin bounds
  let mut lo = diag[0] - (if n > 1 { offdiag[0].abs() } else { 0.0 })
  let mut hi = diag[0] + (if n > 1 { offdiag[0].abs() } else { 0.0 })
  for i = 0; i < n; i = i + 1 {
    let left = if i > 0 { offdiag[i - 1].abs() } else { 0.0 }
    let right = if i + 1 < n { offdiag[i].abs() } else { 0.0 }
    let r = left + right
    if diag[i] - r < lo {
      lo = diag[i] - r
    }
    if diag[i] + r > hi {
      hi = diag[i] + r
    }
  }
  let margin = (hi - lo).abs() * 1.0e-6 + 1.0
  let g_lo = lo - margin
  let g_hi = hi + margin

  let eigs : Array[Double] = []
  let mut upper_bound = g_hi
  for m = 0; m < k; m = m + 1 {
    // Target eigenvalue index (0-based ascending): target = n - 1 - m
    // We want the unique point where sturm_count transitions from <= target to > target
    let target = n - 1 - m
    let mut a = g_lo
    let mut b = upper_bound
    for _iter = 0; _iter < 80; _iter = _iter + 1 {
      let mid = 0.5 * (a + b)
      if mid == a || mid == b {
        break
      }
      let cnt = sturm_count_below(diag, offdiag, mid)
      if cnt <= target {
        a = mid
      } else {
        b = mid
      }
      if (b - a).abs() <= 1.0e-15 * (a.abs() + b.abs() + 1.0) {
        break
      }
    }
    let eig = 0.5 * (a + b)
    eigs.push(eig)
    upper_bound = eig
  }
  Ok(eigs)
}

///|
/// Solve shifted symmetric tridiagonal linear system `(T - shift*I) x = rhs`
/// using O(n) Gaussian elimination with partial pivoting.
fn solve_shifted_tridiag(
  diag : Array[Double],
  offdiag : Array[Double],
  shift : Double,
  rhs : Array[Double],
) -> Array[Double] {
  let n = diag.length()
  let d = Array::makei(n, fn(i) { diag[i] - shift })
  let u1 = Array::makei(n, fn(i) { if i + 1 < n { offdiag[i] } else { 0.0 } })
  let u2 = Array::make(n, 0.0)
  let b = rhs.copy()
  let eps = 1.0e-15 *
    (d[0].abs() + (if n > 1 { offdiag[0].abs() } else { 1.0 }) + 1.0)

  for i = 0; i < n - 1; i = i + 1 {
    let sub = offdiag[i]
    if sub.abs() > d[i].abs() {
      // Swap row i and row i+1
      let td = d[i]
      let tu1 = u1[i]
      let tb = b[i]
      d[i] = sub
      u1[i] = d[i + 1]
      u2[i] = u1[i + 1]
      b[i] = b[i + 1]

      let piv = if d[i].abs() < eps {
        if d[i] >= 0.0 {
          eps
        } else {
          -eps
        }
      } else {
        d[i]
      }
      let mult = td / piv
      d[i + 1] = tu1 - mult * u1[i]
      u1[i + 1] = -mult * u2[i]
      b[i + 1] = tb - mult * b[i]
    } else {
      let piv = if d[i].abs() < eps {
        if d[i] >= 0.0 {
          eps
        } else {
          -eps
        }
      } else {
        d[i]
      }
      let mult = sub / piv
      d[i + 1] = d[i + 1] - mult * u1[i]
      b[i + 1] = b[i + 1] - mult * b[i]
    }
  }

  let x = Array::make(n, 0.0)
  let last_d = if d[n - 1].abs() < eps {
    if d[n - 1] >= 0.0 {
      eps
    } else {
      -eps
    }
  } else {
    d[n - 1]
  }
  x[n - 1] = b[n - 1] / last_d
  if n >= 2 {
    let d2 = if d[n - 2].abs() < eps {
      if d[n - 2] >= 0.0 {
        eps
      } else {
        -eps
      }
    } else {
      d[n - 2]
    }
    x[n - 2] = (b[n - 2] - u1[n - 2] * x[n - 1]) / d2
  }
  let mut i = n - 3
  while i >= 0 {
    let di = if d[i].abs() < eps {
      if d[i] >= 0.0 {
        eps
      } else {
        -eps
      }
    } else {
      d[i]
    }
    x[i] = (b[i] - u1[i] * x[i + 1] - u2[i] * x[i + 2]) / di
    i = i - 1
  }
  x
}

///|
/// Compute a normalized eigenvector of a centrosymmetric tridiagonal matrix `(diag, offdiag)`
/// corresponding to `eigval` and parity `(+1 even, -1 odd)` via inverse iteration + MGS.
fn tridiag_inverse_iteration(
  diag : Array[Double],
  offdiag : Array[Double],
  eigval : Double,
  parity : Int32,
  prev_vecs : Array[Array[Double]],
) -> Result[Array[Double], SpectrumError] {
  let n = diag.length()
  let p_sign = parity.to_double()
  // Deterministic parity-aligned initial guess
  let mut v = Array::makei(n, fn(i) {
    let centered = (n - 1).to_double() * 0.5 - i.to_double()
    if parity > 0 {
      @math.cos((i.to_double() + 0.5) * pi / n.to_double()) + 0.25
    } else {
      centered / (n.to_double() + 1.0)
    }
  })
  // Enforce exact parity & normalize
  for i = 0; i < n / 2; i = i + 1 {
    let avg = 0.5 * (v[i] + p_sign * v[n - 1 - i])
    v[i] = avg
    v[n - 1 - i] = p_sign * avg
  }
  if n % 2 == 1 && parity < 0 {
    v[n / 2] = 0.0
  }
  let mut norm0 = 0.0
  for i = 0; i < n; i = i + 1 {
    norm0 = norm0 + v[i] * v[i]
  }
  norm0 = norm0.sqrt()
  if norm0 == 0.0 {
    v[0] = 1.0
    v[n - 1] = p_sign
    norm0 = 2.0.sqrt()
  }
  for i = 0; i < n; i = i + 1 {
    v[i] = v[i] / norm0
  }

  // Slight deterministic shift perturbation if exact hit causes huge blowup is handled inside solver
  for _iter = 0; _iter < 6; _iter = _iter + 1 {
    let next_v = solve_shifted_tridiag(diag, offdiag, eigval, v)
    // Symmetrize by parity (exact invariant of centrosymmetric Slepian matrix)
    for i = 0; i < n / 2; i = i + 1 {
      let avg = 0.5 * (next_v[i] + p_sign * next_v[n - 1 - i])
      next_v[i] = avg
      next_v[n - 1 - i] = p_sign * avg
    }
    if n % 2 == 1 && parity < 0 {
      next_v[n / 2] = 0.0
    }
    // Modified Gram-Schmidt against previously computed eigenvectors
    for prev in prev_vecs {
      let mut dot = 0.0
      for i = 0; i < n; i = i + 1 {
        dot = dot + prev[i] * next_v[i]
      }
      for i = 0; i < n; i = i + 1 {
        next_v[i] = next_v[i] - dot * prev[i]
      }
    }
    let mut nrm = 0.0
    for i = 0; i < n; i = i + 1 {
      nrm = nrm + next_v[i] * next_v[i]
    }
    nrm = nrm.sqrt()
    if nrm == 0.0 || nrm.is_nan() || nrm.is_inf() {
      return Err(NumericalError("tridiagonal inverse iteration degenerated"))
    }
    for i = 0; i < n; i = i + 1 {
      next_v[i] = next_v[i] / nrm
    }
    v = next_v
  }
  Ok(v)
}

///|
/// Cyclic Jacobi eigensolver for real symmetric `n x n` matrix `a_in`.
/// Returns `(eigenvalues_desc, eigenvectors_by_col)` where `eigvecs[k]` is
/// the unit eigenvector corresponding to `eigenvalues_desc[k]`.
fn symmetric_eigen_jacobi(
  a_in : Array[Array[Double]],
) -> Result[(Array[Double], Array[Array[Double]]), SpectrumError] {
  let n = a_in.length()
  if n == 0 {
    return Err(InvalidInput("empty matrix for symmetric eigensolver"))
  }
  let a : Array[Array[Double]] = Array::makei(n, fn(i) { a_in[i].copy() })
  let v : Array[Array[Double]] = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { if i == j { 1.0 } else { 0.0 } })
  })
  // Symmetrize input defensively
  for i = 0; i < n; i = i + 1 {
    if a[i].length() != n {
      return Err(InvalidInput("matrix must be square"))
    }
    for j = i + 1; j < n; j = j + 1 {
      let avg = 0.5 * (a[i][j] + a[j][i])
      a[i][j] = avg
      a[j][i] = avg
    }
  }
  let max_sweeps = 80
  for _sweep = 0; _sweep < max_sweeps; _sweep = _sweep + 1 {
    let mut off_norm = 0.0
    for p = 0; p < n; p = p + 1 {
      for q = p + 1; q < n; q = q + 1 {
        off_norm = off_norm + a[p][q] * a[p][q]
      }
    }
    if off_norm.sqrt() <= 1.0e-15 {
      break
    }
    for p = 0; p < n - 1; p = p + 1 {
      for q = p + 1; q < n; q = q + 1 {
        let apq = a[p][q]
        if apq.abs() <= 1.0e-16 * (a[p][p].abs() + a[q][q].abs() + 1.0e-30) {
          continue
        }
        let tau = (a[q][q] - a[p][p]) / (2.0 * apq)
        let t = if tau >= 0.0 {
          1.0 / (tau + (1.0 + tau * tau).sqrt())
        } else {
          -1.0 / (-tau + (1.0 + tau * tau).sqrt())
        }
        let c = 1.0 / (1.0 + t * t).sqrt()
        let s = t * c
        let app = a[p][p]
        let aqq = a[q][q]
        a[p][p] = app - t * apq
        a[q][q] = aqq + t * apq
        a[p][q] = 0.0
        a[q][p] = 0.0
        for r = 0; r < n; r = r + 1 {
          if r != p && r != q {
            let arp = a[r][p]
            let arq = a[r][q]
            let nrp = c * arp - s * arq
            let nrq = s * arp + c * arq
            a[r][p] = nrp
            a[p][r] = nrp
            a[r][q] = nrq
            a[q][r] = nrq
          }
        }
        for r = 0; r < n; r = r + 1 {
          let vrp = v[r][p]
          let vrq = v[r][q]
          v[r][p] = c * vrp - s * vrq
          v[r][q] = s * vrp + c * vrq
        }
      }
    }
  }
  // Sort eigenvalues descending along with eigenvector columns
  let order : Array[Int32] = Array::makei(n, fn(i) { i })
  for i = 0; i < n; i = i + 1 {
    let mut best = i
    for j = i + 1; j < n; j = j + 1 {
      if a[order[j]][order[j]] > a[order[best]][order[best]] {
        best = j
      }
    }
    if best != i {
      let tmp = order[i]
      order[i] = order[best]
      order[best] = tmp
    }
  }
  let eigvals : Array[Double] = Array::makei(n, fn(k) { a[order[k]][order[k]] })
  let eigvecs : Array[Array[Double]] = Array::makei(n, fn(k) {
    let col = order[k]
    Array::makei(n, fn(r) { v[r][col] })
  })
  Ok((eigvals, eigvecs))
}

///|
/// One-sided Jacobi SVD for thin real matrix `A` (`m x n`, `m >= n`).
/// Returns `(singular_values_desc, right_singular_matrix_V)` where `V[r][k]` is
/// row `r`, column `k` (sorted by descending singular values).
fn svd_right_vectors_jacobi(
  a_in : Array[Array[Double]],
) -> Result[(Array[Double], Array[Array[Double]]), SpectrumError] {
  let m = a_in.length()
  if m == 0 {
    return Err(InvalidInput("empty matrix for SVD"))
  }
  let n = a_in[0].length()
  if n == 0 || m < n {
    return Err(InvalidInput("one-sided Jacobi SVD requires m >= n > 0"))
  }
  // Store columns of B = A * V for fast dot products
  let cols : Array[Array[Double]] = Array::makei(n, fn(j) {
    Array::makei(m, fn(i) { a_in[i][j] })
  })
  let v_cols : Array[Array[Double]] = Array::makei(n, fn(j) {
    Array::makei(n, fn(i) { if i == j { 1.0 } else { 0.0 } })
  })
  for _sweep = 0; _sweep < 60; _sweep = _sweep + 1 {
    let mut converged = true
    for p = 0; p < n - 1; p = p + 1 {
      for q = p + 1; q < n; q = q + 1 {
        let mut alpha = 0.0
        let mut beta = 0.0
        let mut gamma = 0.0
        for i = 0; i < m; i = i + 1 {
          let bp = cols[p][i]
          let bq = cols[q][i]
          alpha = alpha + bp * bp
          beta = beta + bq * bq
          gamma = gamma + bp * bq
        }
        if gamma.abs() <= 1.0e-15 * (alpha * beta).sqrt() {
          continue
        }
        converged = false
        let zeta = (beta - alpha) / (2.0 * gamma)
        let t = if zeta >= 0.0 {
          1.0 / (zeta + (1.0 + zeta * zeta).sqrt())
        } else {
          -1.0 / (-zeta + (1.0 + zeta * zeta).sqrt())
        }
        let c = 1.0 / (1.0 + t * t).sqrt()
        let s = c * t
        for i = 0; i < m; i = i + 1 {
          let bp = cols[p][i]
          let bq = cols[q][i]
          cols[p][i] = c * bp - s * bq
          cols[q][i] = s * bp + c * bq
        }
        for i = 0; i < n; i = i + 1 {
          let vp = v_cols[p][i]
          let vq = v_cols[q][i]
          v_cols[p][i] = c * vp - s * vq
          v_cols[q][i] = s * vp + c * vq
        }
      }
    }
    if converged {
      break
    }
  }
  let sigmas : Array[Double] = Array::makei(n, fn(j) {
    let mut s2 = 0.0
    for i = 0; i < m; i = i + 1 {
      s2 = s2 + cols[j][i] * cols[j][i]
    }
    s2.sqrt()
  })
  let order : Array[Int32] = Array::makei(n, fn(i) { i })
  for i = 0; i < n; i = i + 1 {
    let mut best = i
    for j = i + 1; j < n; j = j + 1 {
      if sigmas[order[j]] > sigmas[order[best]] {
        best = j
      }
    }
    if best != i {
      let tmp = order[i]
      order[i] = order[best]
      order[best] = tmp
    }
  }
  let s_sorted : Array[Double] = Array::makei(n, fn(k) { sigmas[order[k]] })
  let v_mat : Array[Array[Double]] = Array::makei(n, fn(r) {
    Array::makei(n, fn(k) { v_cols[order[k]][r] })
  })
  Ok((s_sorted, v_mat))
}

///|
/// Eigenvalues of a 2x2 real block `[[a, b], [c, d]]`.
fn eig_2x2(
  a : Double,
  b : Double,
  c : Double,
  d : Double,
) -> (Complex, Complex) {
  let half_tr = 0.5 * (a + d)
  let diff = a - d
  let disc = diff * diff + 4.0 * b * c
  if disc >= 0.0 {
    let s = 0.5 * disc.sqrt()
    (Complex::new(half_tr + s, 0.0), Complex::new(half_tr - s, 0.0))
  } else {
    let s = 0.5 * (-disc).sqrt()
    (Complex::new(half_tr, s), Complex::new(half_tr, -s))
  }
}

///|
/// Parlett-Reinsch diagonal balancing (powers of 2) to improve QR conditioning.
fn balance_matrix(h : Array[Array[Double]]) -> Unit {
  let n = h.length()
  let radix = 2.0
  let sqrdx = radix * radix
  for _pass = 0; _pass < 20; _pass = _pass + 1 {
    let mut converged = true
    for i = 0; i < n; i = i + 1 {
      let mut r = 0.0
      let mut c = 0.0
      for j = 0; j < n; j = j + 1 {
        if j != i {
          c = c + h[j][i].abs()
          r = r + h[i][j].abs()
        }
      }
      if c != 0.0 && r != 0.0 {
        let mut g = r / radix
        let mut f = 1.0
        let s = c + r
        while c < g {
          f = f * radix
          c = c * sqrdx
        }
        g = r * radix
        while c > g {
          f = f / radix
          c = c / sqrdx
        }
        if (c + r) / f < 0.95 * s {
          converged = false
          let inv_f = 1.0 / f
          for j = 0; j < n; j = j + 1 {
            h[i][j] = h[i][j] * inv_f
          }
          for j = 0; j < n; j = j + 1 {
            h[j][i] = h[j][i] * f
          }
        }
      }
    }
    if converged {
      break
    }
  }
}

///|
/// Reduce general real `n x n` matrix `h` to Upper Hessenberg form in-place
/// using Householder similarity transformations.
fn reduce_to_hessenberg(h : Array[Array[Double]]) -> Unit {
  let n = h.length()
  if n <= 2 {
    return
  }
  for k = 0; k < n - 2; k = k + 1 {
    let mut norm2 = 0.0
    for i = k + 1; i < n; i = i + 1 {
      norm2 = norm2 + h[i][k] * h[i][k]
    }
    let norm = norm2.sqrt()
    if norm <= 1.0e-30 {
      continue
    }
    let alpha = if h[k + 1][k] >= 0.0 { -norm } else { norm }
    let v_len = n - k - 1
    let v = Array::make(v_len, 0.0)
    v[0] = h[k + 1][k] - alpha
    let mut vnorm2 = v[0] * v[0]
    for i = k + 2; i < n; i = i + 1 {
      v[i - k - 1] = h[i][k]
      vnorm2 = vnorm2 + h[i][k] * h[i][k]
    }
    if vnorm2 <= 1.0e-30 {
      continue
    }
    let beta = 2.0 / vnorm2
    // Left multiply: H[k+1..n, k..n] <- (I - beta v v^T) H[k+1..n, k..n]
    for j = k; j < n; j = j + 1 {
      let mut dot = 0.0
      for i = 0; i < v_len; i = i + 1 {
        dot = dot + v[i] * h[k + 1 + i][j]
      }
      let sc = beta * dot
      for i = 0; i < v_len; i = i + 1 {
        h[k + 1 + i][j] = h[k + 1 + i][j] - sc * v[i]
      }
    }
    // Right multiply: H[0..n, k+1..n] <- H[0..n, k+1..n] (I - beta v v^T)
    for i = 0; i < n; i = i + 1 {
      let mut dot = 0.0
      for j = 0; j < v_len; j = j + 1 {
        dot = dot + h[i][k + 1 + j] * v[j]
      }
      let sc = beta * dot
      for j = 0; j < v_len; j = j + 1 {
        h[i][k + 1 + j] = h[i][k + 1 + j] - sc * v[j]
      }
    }
    for i = k + 2; i < n; i = i + 1 {
      h[i][k] = 0.0
    }
  }
}

///|
/// Compute all complex eigenvalues of a general real `n x n` matrix via
/// Balancing + Householder Hessenberg + Francis Double-Shift Implicit QR.
fn real_matrix_eigenvalues(
  a_in : Array[Array[Double]],
) -> Result[Array[Complex], SpectrumError] {
  let n = a_in.length()
  if n == 0 {
    return Ok([])
  }
  if n == 1 {
    return Ok([Complex::new(a_in[0][0], 0.0)])
  }
  if n == 2 {
    let (e1, e2) = eig_2x2(a_in[0][0], a_in[0][1], a_in[1][0], a_in[1][1])
    return Ok([e1, e2])
  }
  let h : Array[Array[Double]] = Array::makei(n, fn(i) { a_in[i].copy() })
  balance_matrix(h)
  reduce_to_hessenberg(h)

  let mut h_norm = 0.0
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < n; j = j + 1 {
      h_norm = h_norm + h[i][j].abs()
    }
  }
  let eps = 2.220446049250313e-16
  let eigs : Array[Complex] = []
  let mut nn = n - 1
  let mut iter = 0
  let max_iter = 60 * n

  while nn >= 0 {
    // Search for single small subdiagonal element starting from nn
    let mut l = nn
    while l > 0 {
      let mut s = h[l - 1][l - 1].abs() + h[l][l].abs()
      if s == 0.0 {
        s = h_norm
      }
      if h[l][l - 1].abs() <= eps * s {
        h[l][l - 1] = 0.0
        break
      }
      l = l - 1
    }
    if l == nn {
      eigs.push(Complex::new(h[nn][nn], 0.0))
      nn = nn - 1
      iter = 0
    } else if l == nn - 1 {
      let (e1, e2) = eig_2x2(
        h[nn - 1][nn - 1],
        h[nn - 1][nn],
        h[nn][nn - 1],
        h[nn][nn],
      )
      eigs.push(e1)
      eigs.push(e2)
      nn = nn - 2
      iter = 0
    } else {
      iter = iter + 1
      if iter > max_iter {
        return Err(
          NumericalError("Francis QR eigenvalue iteration failed to converge"),
        )
      }
      // Form shift (exceptional shift every 10 iterations to break symmetry cycles)
      let mut x = h[nn][nn]
      let mut y = h[nn - 1][nn - 1]
      let mut w = h[nn][nn - 1] * h[nn - 1][nn]
      let mut s_shift = x + y
      let mut t_shift = x * y - w
      if iter == 10 || iter == 20 || iter % 15 == 0 {
        let s_ex = h[nn][nn - 1].abs() + h[nn - 1][nn - 2].abs()
        x = 0.75 * s_ex
        y = x
        w = -0.4375 * s_ex * s_ex
        s_shift = x + y
        t_shift = x * y - w
      }
      // Look for two consecutive small subdiagonal elements to start bulge chase
      let mut m = nn - 2
      let mut p = 0.0
      let mut q = 0.0
      let mut r = 0.0
      while m >= l {
        let h_mm = h[m][m]
        p = h_mm * (h_mm - s_shift) + t_shift + h[m][m + 1] * h[m + 1][m]
        q = h[m + 1][m] * (h_mm + h[m + 1][m + 1] - s_shift)
        r = h[m + 1][m] * h[m + 2][m + 1]
        let sc = p.abs() + q.abs() + r.abs()
        if sc > 0.0 {
          p = p / sc
          q = q / sc
          r = r / sc
        }
        if m == l {
          break
        }
        let lhs = h[m][m - 1].abs() * (q.abs() + r.abs())
        let rhs = eps *
          p.abs() *
          (h[m - 1][m - 1].abs() + h_mm.abs() + h[m + 1][m + 1].abs())
        if lhs <= rhs {
          break
        }
        m = m - 1
      }
      for i = m + 2; i <= nn; i = i + 1 {
        h[i][i - 2] = 0.0
        if i != m + 2 {
          h[i][i - 3] = 0.0
        }
      }
      // Double QR bulge chase along rows m..nn-1
      for k = m; k <= nn - 1; k = k + 1 {
        let not_last = k != nn - 1
        if k != m {
          p = h[k][k - 1]
          q = h[k + 1][k - 1]
          r = if not_last { h[k + 2][k - 1] } else { 0.0 }
          let scale = p.abs() + q.abs() + r.abs()
          if scale == 0.0 {
            continue
          }
          p = p / scale
          q = q / scale
          r = r / scale
        }
        let mut s_norm = (p * p + q * q + r * r).sqrt()
        if s_norm == 0.0 {
          continue
        }
        if p < 0.0 {
          s_norm = -s_norm
        }
        if k != m {
          h[k][k - 1] = -s_norm *
            (
              h[k][k - 1].abs() +
              h[k + 1][k - 1].abs() +
              (if not_last { h[k + 2][k - 1].abs() } else { 0.0 })
            )
        } else if l != m {
          h[k][k - 1] = -h[k][k - 1]
        }
        p = p + s_norm
        let xk = p / s_norm
        let yk = q / s_norm
        let zk = r / s_norm
        q = q / p
        r = r / p
        // Row modification
        for j = k; j < n; j = j + 1 {
          let mut pj = h[k][j] + q * h[k + 1][j]
          if not_last {
            pj = pj + r * h[k + 2][j]
            h[k + 2][j] = h[k + 2][j] - pj * zk
          }
          h[k + 1][j] = h[k + 1][j] - pj * yk
          h[k][j] = h[k][j] - pj * xk
        }
        // Column modification
        let max_row = if k + 3 < nn { k + 3 } else { nn }
        for i = 0; i <= max_row; i = i + 1 {
          let mut pi_val = xk * h[i][k] + yk * h[i][k + 1]
          if not_last {
            pi_val = pi_val + zk * h[i][k + 2]
            h[i][k + 2] = h[i][k + 2] - pi_val * r
          }
          h[i][k + 1] = h[i][k + 1] - pi_val * q
          h[i][k] = h[i][k] - pi_val
        }
      }
    }
  }
  Ok(eigs)
}

///|
/// Evaluate monic polynomial `P(z) = z^p + a[0]*z^{p-1} + ... + a[p-1]` and its derivative `P'(z)`.
fn eval_monic_poly_deriv(
  coeffs : Array[Double],
  z : Complex,
) -> (Complex, Complex) {
  let mut p_val = Complex::new(1.0, 0.0)
  let mut dp_val = Complex::new(0.0, 0.0)
  for c in coeffs {
    dp_val = dp_val.mul(z).add(p_val)
    p_val = p_val.mul(z).add(Complex::new(c, 0.0))
  }
  (p_val, dp_val)
}

///|
/// Find all complex roots of the monic polynomial
/// `z^p + coeffs[0]*z^{p-1} + ... + coeffs[p-1] = 0`
/// via Companion Matrix Francis QR followed by Aberth-Ehrlich polishing.
fn poly_roots_monic(
  coeffs : Array[Double],
) -> Result[Array[Complex], SpectrumError] {
  let p = coeffs.length()
  if p == 0 {
    return Ok([])
  }
  if p == 1 {
    return Ok([Complex::new(-coeffs[0], 0.0)])
  }
  // Build p x p Frobenius companion matrix
  let comp : Array[Array[Double]] = Array::makei(p, fn(r) {
    Array::makei(p, fn(c) {
      if r == 0 {
        -coeffs[c]
      } else if c == r - 1 {
        1.0
      } else {
        0.0
      }
    })
  })
  let roots = match real_matrix_eigenvalues(comp) {
    Err(e) => return Err(e)
    Ok(r) => r
  }
  // Aberth-Ehrlich polishing (12 sweeps) for full machine precision on simple roots
  for _sweep = 0; _sweep < 12; _sweep = _sweep + 1 {
    let mut max_step = 0.0
    for i = 0; i < p; i = i + 1 {
      let zi = roots[i]
      let (pv, dpv) = eval_monic_poly_deriv(coeffs, zi)
      if pv.abs() <= 1.0e-15 || dpv.norm2() <= 1.0e-30 {
        continue
      }
      let newton = match pv.div(dpv) {
        Err(e) => return Err(e)
        Ok(q) => q
      }
      let mut sum_inv = Complex::new(0.0, 0.0)
      for j = 0; j < p; j = j + 1 {
        if j != i {
          let diff = zi.sub(roots[j])
          if diff.norm2() > 1.0e-30 {
            match Complex::new(1.0, 0.0).div(diff) {
              Ok(inv_d) => sum_inv = sum_inv.add(inv_d)
              Err(e) => return Err(e)
            }
          }
        }
      }
      let denom = Complex::new(1.0, 0.0).sub(newton.mul(sum_inv))
      if denom.norm2() <= 1.0e-30 {
        continue
      }
      match newton.div(denom) {
        Err(e) => return Err(e)
        Ok(step) => {
          let s_abs = step.abs()
          if s_abs < 1.0 && !s_abs.is_nan() {
            roots[i] = zi.sub(step)
            if s_abs > max_step {
              max_step = s_abs
            }
          }
        }
      }
    }
    if max_step <= 1.0e-14 {
      break
    }
  }
  Ok(roots)
}
