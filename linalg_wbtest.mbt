///|
test "linalg: ln_gamma matches exact factorial and half-integer values" {
  // Gamma(5) = 24, Gamma(0.5) = sqrt(pi)
  let g5 = @math.exp(ln_gamma(5.0))
  assert_true((g5 - 24.0).abs() < 1.0e-12)
  let ghalf = @math.exp(ln_gamma(0.5))
  assert_true((ghalf - pi.sqrt()).abs() < 1.0e-12)
  let g025 = @math.exp(ln_gamma(0.25))
  // Reflection identity Gamma(0.25) * Gamma(0.75) = pi / sin(pi/4) = pi * sqrt(2)
  let g075 = @math.exp(ln_gamma(0.75))
  assert_true((g025 * g075 - pi * 2.0.sqrt()).abs() < 1.0e-11)
}

///|
test "linalg: radix-2 FFT and general DFT satisfy Parseval and round-trip" {
  let n = next_power_of_two(13)
  assert_eq(n, 16)
  let x : Array[Double] = Array::makei(n, fn(i) {
    @math.cos(2.0 * pi * 3.0 * i.to_double() / n.to_double()) +
    0.5 * @math.sin(2.0 * pi * 5.0 * i.to_double() / n.to_double())
  })
  let spec = match dft_real(x, n) {
    Ok(s) => s
    Err(_) => fail("dft_real failed")
  }
  let mut time_e = 0.0
  for v in x {
    time_e = time_e + v * v
  }
  let mut freq_e = 0.0
  for c in spec {
    freq_e = freq_e + c.norm2()
  }
  assert_true((time_e - freq_e / n.to_double()).abs() < 1.0e-12)
  // Inverse FFT recovers original signal
  let re = Array::makei(n, fn(i) { spec[i].re })
  let im = Array::makei(n, fn(i) { spec[i].im })
  match fft_radix2_inplace(re, im, true) {
    Ok(_) => ()
    Err(_) => fail("inverse fft failed")
  }
  for i = 0; i < n; i = i + 1 {
    assert_true((re[i] - x[i]).abs() < 1.0e-12)
    assert_true(im[i].abs() < 1.0e-12)
  }
  // Non-power-of-two DFT
  let spec12 = match dft_real(x, 12) {
    Ok(s) => s
    Err(_) => fail("dft_real(12) failed")
  }
  assert_eq(spec12.length(), 12)
}

///|
test "linalg: linear solver, real/complex QR least squares, and Jacobi SVD" {
  let a = [[3.0, 1.0], [1.0, 2.0]]
  let b = [9.0, 8.0]
  let sol = match solve_real_linear(a, b) {
    Ok(v) => v
    Err(_) => fail("solve_real_linear failed")
  }
  assert_true((sol[0] - 2.0).abs() < 1.0e-13)
  assert_true((sol[1] - 3.0).abs() < 1.0e-13)
  // Overdetermined real QR LS
  let a_ls = [[1.0, 0.0], [1.0, 1.0], [1.0, 2.0], [1.0, 3.0]]
  let b_ls = [1.0, 3.0, 5.0, 7.0]
  let x_ls = match solve_real_ls_qr(a_ls, b_ls) {
    Ok(v) => v
    Err(_) => fail("solve_real_ls_qr failed")
  }
  assert_true((x_ls[0] - 1.0).abs() < 1.0e-13)
  assert_true((x_ls[1] - 2.0).abs() < 1.0e-13)
  // Complex QR LS
  let ac = [
    [Complex::new(1.0, 0.0), Complex::new(0.0, 1.0)],
    [Complex::new(1.0, 1.0), Complex::new(1.0, 0.0)],
    [Complex::new(0.0, 1.0), Complex::new(1.0, -1.0)],
  ]
  let true_c = [Complex::new(2.0, -1.0), Complex::new(-0.5, 1.5)]
  let bc : Array[Complex] = Array::makei(3, fn(r) {
    ac[r][0].mul(true_c[0]).add(ac[r][1].mul(true_c[1]))
  })
  let xc = match solve_complex_ls_qr(ac, bc) {
    Ok(v) => v
    Err(_) => fail("solve_complex_ls_qr failed")
  }
  assert_true(xc[0].sub(true_c[0]).abs() < 1.0e-12)
  assert_true(xc[1].sub(true_c[1]).abs() < 1.0e-12)
  // One-sided Jacobi SVD orthogonality
  let (sigmas, vmat) = match svd_right_vectors_jacobi(a_ls) {
    Ok(res) => res
    Err(_) => fail("svd failed")
  }
  assert_true(sigmas[0] > sigmas[1])
  let dot_v = vmat[0][0] * vmat[0][1] + vmat[1][0] * vmat[1][1]
  assert_true(dot_v.abs() < 1.0e-13)
}

///|
test "linalg: symmetric Jacobi, tridiagonal Sturm/inverse-iter, and Francis QR roots" {
  // Symmetric Jacobi on 3x3 matrix
  let sym = [[4.0, 1.0, 0.0], [1.0, 3.0, 1.0], [0.0, 1.0, 2.0]]
  let (evals, evecs) = match symmetric_eigen_jacobi(sym) {
    Ok(res) => res
    Err(_) => fail("jacobi failed")
  }
  assert_true((evals[0] + evals[1] + evals[2] - 9.0).abs() < 1.0e-12)
  // Check A v = lambda v
  for k = 0; k < 3; k = k + 1 {
    for r = 0; r < 3; r = r + 1 {
      let mut av = 0.0
      for c = 0; c < 3; c = c + 1 {
        av = av + sym[r][c] * evecs[k][c]
      }
      assert_true((av - evals[k] * evecs[k][r]).abs() < 1.0e-12)
    }
  }
  // Tridiagonal Sturm + inverse iteration
  let diag = [4.0, 3.0, 3.0, 4.0]
  let off = [1.0, 2.0, 1.0]
  let top2 = match tridiag_largest_eigenvalues(diag, off, 2) {
    Ok(v) => v
    Err(_) => fail("sturm failed")
  }
  let v0 = match tridiag_inverse_iteration(diag, off, top2[0], 1, []) {
    Ok(v) => v
    Err(_) => fail("inv iter 0 failed")
  }
  let v1 = match tridiag_inverse_iteration(diag, off, top2[1], -1, [v0]) {
    Ok(v) => v
    Err(_) => fail("inv iter 1 failed")
  }
  let mut orth = 0.0
  for i = 0; i < 4; i = i + 1 {
    orth = orth + v0[i] * v1[i]
  }
  assert_true(orth.abs() < 1.0e-13)
  // Polynomial roots of (z - 0.5)(z^2 + 0.25) = z^3 - 0.5 z^2 + 0.25 z - 0.125
  let roots = match poly_roots_monic([-0.5, 0.25, -0.125]) {
    Ok(r) => r
    Err(_) => fail("poly_roots failed")
  }
  assert_eq(roots.length(), 3)
  for r in roots {
    let (pv, _) = eval_monic_poly_deriv([-0.5, 0.25, -0.125], r)
    assert_true(pv.abs() < 1.0e-13)
  }
}
