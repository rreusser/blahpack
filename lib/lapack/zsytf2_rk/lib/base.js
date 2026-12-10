/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-statements, max-depth, max-lines-per-function, max-lines */

// MODULES //

const FLOAT64_SMALLEST_NORMAL = 2.2250738585072014e-308;
import { maxnum, reinterpret } from '../../../util.js';
import izamax from '../../../blas/izamax/lib/base.js';
import zscal from '../../../blas/zscal/lib/base.js';
import zswap from '../../../blas/zswap/lib/base.js';
import zsyr from './../../zsyr/lib/base.js';
import cmplx from '../../../cmplx.js';


// VARIABLES //

// Complex scalar arguments, reused: set before the calls that read them (callees only read `.re` and `.im`)
const SCALAR = { 're': 0.0, 'im': 0.0 };

const ALPHA = ( 1.0 + Math.sqrt( 17.0 ) ) / 8.0;
const SFMIN = FLOAT64_SMALLEST_NORMAL;
const CDIV = new Float64Array( 2 );


// MAIN //

/**
* Computes the factorization of a complex symmetric indefinite matrix using the bounded Bunch-Kaufman (rook) diagonal pivoting method (BLAS2 unblocked algorithm).
*
* ```text
* A = P*U*D*(U^T)*(P^T)  or  A = P*L*D*(L^T)*(P^T)
* ```
*
* where `U` (or `L`) is unit upper (lower) triangular, `P` is a permutation, and `D` is complex symmetric and block diagonal with `1x1` and `2x2` blocks.
*
* The diagonal of `D` is stored on the diagonal of `A`; the super-/sub-diagonal entries of `D` are returned in `e`. `IPIV` uses the 0-based encoding with bitwise-NOT for `2x2` blocks.
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix `A`
* @param {Complex128Array} A - input/output complex symmetric matrix
* @param {integer} strideA1 - stride of dimension 1 of `A` (in complex elements)
* @param {integer} strideA2 - stride of dimension 2 of `A` (in complex elements)
* @param {NonNegativeInteger} offsetA - complex-element offset for `A`
* @param {Complex128Array} e - output super-/sub-diagonal entries of `D`
* @param {integer} strideE - stride for `e`
* @param {NonNegativeInteger} offsetE - complex-element offset for `e`
* @param {Int32Array} IPIV - pivot index output array (0-based)
* @param {integer} strideIPIV - stride for `IPIV`
* @param {NonNegativeInteger} offsetIPIV - index offset for `IPIV`
* @returns {integer} info - `0` on success; `k>0` (1-based) if `D(k,k)` is exactly zero
*/
function zsytf2rk( uplo, N, A, strideA1, strideA2, offsetA, e, strideE, offsetE, IPIV, strideIPIV, offsetIPIV ) {
	let absakk, colmax, rowmax, itemp, kstep, dtemp, wkm1R, wkm1I, wkp1R, wkp1I;
	let done, info, imax, jmax, d11R, d11I, d12R, d12I, d21R, d21I, d22R, d22I;
	let wkR, wkI, r1R, r1I, tR, tI, tr, ti, ii, kk, kp = NaN, p1, p2, p3, p4, p, k, i;
	let j;

	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const oa2 = offsetA * 2;
	const se2 = strideE * 2;
	const oe2 = offsetE * 2;
	const Av = reinterpret( A, 0 );
	const Ev = reinterpret( e, 0 );
	info = 0;

	if ( N === 0 ) {
		return 0;
	}

	if ( uplo === 'upper' ) {
		// Factorize A as U * D * U^T using the upper triangle of A.
		Ev[ oe2 ] = 0.0;
		Ev[ oe2 + 1 ] = 0.0;

		k = N - 1;
		while ( k >= 0 ) {
			kstep = 1;
			p = k;

			// ABSAKK = CABS1(A(k,k)).
			p1 = oa2 + (k * sa1) + (k * sa2);
			absakk = Math.abs( Av[ p1 ] ) + Math.abs( Av[ p1 + 1 ] );

			if ( k > 0 ) {
				imax = izamax( k, A, strideA1, offsetA + (k * strideA2) );
				p2 = oa2 + (imax * sa1) + (k * sa2);
				colmax = Math.abs( Av[ p2 ] ) + Math.abs( Av[ p2 + 1 ] );
			} else {
				colmax = 0.0;
				imax = 0;
			}

			if ( maxnum( absakk, colmax ) === 0.0 ) {
				if ( info === 0 ) {
					info = k + 1;
				}
				kp = k;
				if ( k > 0 ) {
					Ev[ oe2 + (k * se2) ] = 0.0;
					Ev[ oe2 + (k * se2) + 1 ] = 0.0;
				}
			} else {
				if ( absakk >= ALPHA * colmax ) {
					kp = k;
				} else {
					done = false;
					while ( !done ) {
						if ( imax === k ) {
							rowmax = 0.0;
							jmax = imax;
						} else {
							jmax = imax + 1 + izamax( k - imax, A, strideA2, offsetA + (imax * strideA1) + (( imax + 1 ) * strideA2) );
							p3 = oa2 + (imax * sa1) + (jmax * sa2);
							rowmax = Math.abs( Av[ p3 ] ) + Math.abs( Av[ p3 + 1 ] );
						}

						if ( imax > 0 ) {
							itemp = izamax( imax, A, strideA1, offsetA + (imax * strideA2) );
							p4 = oa2 + (itemp * sa1) + (imax * sa2);
							dtemp = Math.abs( Av[ p4 ] ) + Math.abs( Av[ p4 + 1 ] );
							if ( dtemp > rowmax ) {
								rowmax = dtemp;
								jmax = itemp;
							}
						}

						// CABS1(A(imax,imax)).
						p4 = oa2 + (imax * sa1) + (imax * sa2);
						if ( ( Math.abs( Av[ p4 ] ) + Math.abs( Av[ p4 + 1 ] ) ) >= ALPHA * rowmax ) {
							kp = imax;
							done = true;
						} else if ( p === jmax || rowmax <= colmax ) {
							kp = imax;
							kstep = 2;
							done = true;
						} else {
							p = imax;
							colmax = rowmax;
							imax = jmax;
						}
					}
				}

				kk = k - kstep + 1;

				// First swap: K <-> P for 2x2 pivot.
				if ( kstep === 2 && p !== k ) {
					if ( p > 0 ) {
						zswap( p, A, strideA1, offsetA + (k * strideA2), A, strideA1, offsetA + (p * strideA2) );
					}
					if ( p < k - 1 ) {
						zswap( k - p - 1, A, strideA1, offsetA + (( p + 1 ) * strideA1) + (k * strideA2), A, strideA2, offsetA + (p * strideA1) + (( p + 1 ) * strideA2) );
					}
					// Swap A(k,k) <-> A(p,p).
					p1 = oa2 + (k * sa1) + (k * sa2);
					p2 = oa2 + (p * sa1) + (p * sa2);
					tR = Av[ p1 ];
					tI = Av[ p1 + 1 ];
					Av[ p1 ] = Av[ p2 ];
					Av[ p1 + 1 ] = Av[ p2 + 1 ];
					Av[ p2 ] = tR;
					Av[ p2 + 1 ] = tI;

					// Swap trailing rows K and P across columns K+1..N-1.
					if ( k < N - 1 ) {
						zswap( N - k - 1, A, strideA2, offsetA + (k * strideA1) + (( k + 1 ) * strideA2), A, strideA2, offsetA + (p * strideA1) + (( k + 1 ) * strideA2) );
					}
				}

				// Second swap: KK <-> KP.
				if ( kp !== kk ) {
					if ( kp > 0 ) {
						zswap( kp, A, strideA1, offsetA + (kk * strideA2), A, strideA1, offsetA + (kp * strideA2) );
					}
					if ( kk > 0 && kp < kk - 1 ) {
						zswap( kk - kp - 1, A, strideA1, offsetA + (( kp + 1 ) * strideA1) + (kk * strideA2), A, strideA2, offsetA + (kp * strideA1) + (( kp + 1 ) * strideA2) );
					}
					p1 = oa2 + (kk * sa1) + (kk * sa2);
					p2 = oa2 + (kp * sa1) + (kp * sa2);
					tR = Av[ p1 ];
					tI = Av[ p1 + 1 ];
					Av[ p1 ] = Av[ p2 ];
					Av[ p1 + 1 ] = Av[ p2 + 1 ];
					Av[ p2 ] = tR;
					Av[ p2 + 1 ] = tI;
					if ( kstep === 2 ) {
						// Swap A(k-1,k) <-> A(kp,k).
						p1 = oa2 + (( k - 1 ) * sa1) + (k * sa2);
						p2 = oa2 + (kp * sa1) + (k * sa2);
						tR = Av[ p1 ];
						tI = Av[ p1 + 1 ];
						Av[ p1 ] = Av[ p2 ];
						Av[ p1 + 1 ] = Av[ p2 + 1 ];
						Av[ p2 ] = tR;
						Av[ p2 + 1 ] = tI;
					}
					if ( k < N - 1 ) {
						zswap( N - k - 1, A, strideA2, offsetA + (kk * strideA1) + (( k + 1 ) * strideA2), A, strideA2, offsetA + (kp * strideA1) + (( k + 1 ) * strideA2) );
					}
				}

				// Update the leading submatrix.
				if ( kstep === 1 ) {
					if ( k > 0 ) {
						p1 = oa2 + (k * sa1) + (k * sa2);

						// CABS1(A(k,k)) >= SFMIN ?
						if ( ( Math.abs( Av[ p1 ] ) + Math.abs( Av[ p1 + 1 ] ) ) >= SFMIN ) {
							// D11 = CONE / A(k,k)
							cmplx.divTo( CDIV, 0, 1.0, 0.0, Av[ p1 ], Av[ p1 + 1 ] );
							r1R = CDIV[ 0 ];
							r1I = CDIV[ 1 ];
							SCALAR.re = -r1R;
							SCALAR.im = -r1I;
							zsyr( uplo, k, SCALAR, A, strideA1, offsetA + (k * strideA2), A, strideA1, strideA2, offsetA );
							SCALAR.re = r1R;
							SCALAR.im = r1I;
							zscal( k, SCALAR, A, strideA1, offsetA + (k * strideA2) );
						} else {
							// Near-underflow rescaling path.
							d11R = Av[ p1 ];
							d11I = Av[ p1 + 1 ];
							for ( ii = 0; ii < k; ii++ ) {
								p2 = oa2 + (ii * sa1) + (k * sa2);
								cmplx.divTo( CDIV, 0, Av[ p2 ], Av[ p2 + 1 ], d11R, d11I );
								Av[ p2 ] = CDIV[ 0 ];
								Av[ p2 + 1 ] = CDIV[ 1 ];
							}
							SCALAR.re = -d11R;
							SCALAR.im = -d11I;
							zsyr( uplo, k, SCALAR, A, strideA1, offsetA + (k * strideA2), A, strideA1, strideA2, offsetA );
						}
						Ev[ oe2 + (k * se2) ] = 0.0;
						Ev[ oe2 + (k * se2) + 1 ] = 0.0;
					}
				} else if ( k > 1 ) {
					// 2x2 pivot block D(k-1..k).
					// D12 = A(k-1,k)
					p1 = oa2 + (( k - 1 ) * sa1) + (k * sa2);
					d12R = Av[ p1 ];
					d12I = Av[ p1 + 1 ];

					// D22 = A(k-1,k-1) / D12
					p2 = oa2 + (( k - 1 ) * sa1) + (( k - 1 ) * sa2);
					cmplx.divTo( CDIV, 0, Av[ p2 ], Av[ p2 + 1 ], d12R, d12I );
					d22R = CDIV[ 0 ];
					d22I = CDIV[ 1 ];

					// D11 = A(k,k) / D12
					p3 = oa2 + (k * sa1) + (k * sa2);
					cmplx.divTo( CDIV, 0, Av[ p3 ], Av[ p3 + 1 ], d12R, d12I );
					d11R = CDIV[ 0 ];
					d11I = CDIV[ 1 ];

					// T = 1 / (D11*D22 - 1)
					tr = ( d11R * d22R ) - ( d11I * d22I ) - 1.0;
					ti = ( d11R * d22I ) + ( d11I * d22R );
					cmplx.divTo( CDIV, 0, 1.0, 0.0, tr, ti );
					r1R = CDIV[ 0 ];
					r1I = CDIV[ 1 ];

					for ( j = k - 2; j >= 0; j-- ) {
						// WKM1 = T * (D11*A(j,k-1) - A(j,k))
						p1 = oa2 + (j * sa1) + (( k - 1 ) * sa2);
						p2 = oa2 + (j * sa1) + (k * sa2);
						tr = ( d11R * Av[ p1 ] ) - ( d11I * Av[ p1 + 1 ] ) - Av[ p2 ];
						ti = ( d11R * Av[ p1 + 1 ] ) + ( d11I * Av[ p1 ] ) - Av[ p2 + 1 ];
						wkm1R = ( r1R * tr ) - ( r1I * ti );
						wkm1I = ( r1R * ti ) + ( r1I * tr );

						// WK = T * (D22*A(j,k) - A(j,k-1))
						tr = ( d22R * Av[ p2 ] ) - ( d22I * Av[ p2 + 1 ] ) - Av[ p1 ];
						ti = ( d22R * Av[ p2 + 1 ] ) + ( d22I * Av[ p2 ] ) - Av[ p1 + 1 ];
						wkR = ( r1R * tr ) - ( r1I * ti );
						wkI = ( r1R * ti ) + ( r1I * tr );

						for ( i = j; i >= 0; i-- ) {
							// A(i,j) = A(i,j) - (A(i,k)/D12)*WK - (A(i,k-1)/D12)*WKM1
							p3 = oa2 + (i * sa1) + (j * sa2);
							p4 = oa2 + (i * sa1) + (k * sa2);
							cmplx.divTo( CDIV, 0, Av[ p4 ], Av[ p4 + 1 ], d12R, d12I );
							Av[ p3 ] -= ( CDIV[ 0 ] * wkR ) - ( CDIV[ 1 ] * wkI );
							Av[ p3 + 1 ] -= ( CDIV[ 0 ] * wkI ) + ( CDIV[ 1 ] * wkR );
							p4 = oa2 + (i * sa1) + (( k - 1 ) * sa2);
							cmplx.divTo( CDIV, 0, Av[ p4 ], Av[ p4 + 1 ], d12R, d12I );
							Av[ p3 ] -= ( CDIV[ 0 ] * wkm1R ) - ( CDIV[ 1 ] * wkm1I );
							Av[ p3 + 1 ] -= ( CDIV[ 0 ] * wkm1I ) + ( CDIV[ 1 ] * wkm1R );
						}
						// A(j,k) = WK / D12
						cmplx.divTo( CDIV, 0, wkR, wkI, d12R, d12I );
						Av[ p2 ] = CDIV[ 0 ];
						Av[ p2 + 1 ] = CDIV[ 1 ];

						// A(j,k-1) = WKM1 / D12
						cmplx.divTo( CDIV, 0, wkm1R, wkm1I, d12R, d12I );
						Av[ p1 ] = CDIV[ 0 ];
						Av[ p1 + 1 ] = CDIV[ 1 ];
					}
				}

				if ( kstep === 2 ) {
					// Copy A(k-1,k) into E and zero it out.
					p1 = oa2 + (( k - 1 ) * sa1) + (k * sa2);
					Ev[ oe2 + (k * se2) ] = Av[ p1 ];
					Ev[ oe2 + (k * se2) + 1 ] = Av[ p1 + 1 ];
					Ev[ oe2 + (( k - 1 ) * se2) ] = 0.0;
					Ev[ oe2 + (( k - 1 ) * se2) + 1 ] = 0.0;
					Av[ p1 ] = 0.0;
					Av[ p1 + 1 ] = 0.0;
				}
			}

			if ( kstep === 1 ) {
				IPIV[ offsetIPIV + (k * strideIPIV) ] = kp;
			} else {
				IPIV[ offsetIPIV + (k * strideIPIV) ] = ~p;
				IPIV[ offsetIPIV + (( k - 1 ) * strideIPIV) ] = ~kp;
			}

			k -= kstep;
		}
	} else {
		// Factorize A as L * D * L^T using the lower triangle of A.
		Ev[ oe2 + (( N - 1 ) * se2) ] = 0.0;
		Ev[ oe2 + (( N - 1 ) * se2) + 1 ] = 0.0;

		k = 0;
		while ( k < N ) {
			kstep = 1;
			p = k;

			p1 = oa2 + (k * sa1) + (k * sa2);
			absakk = Math.abs( Av[ p1 ] ) + Math.abs( Av[ p1 + 1 ] );

			if ( k < N - 1 ) {
				imax = k + 1 + izamax( N - k - 1, A, strideA1, offsetA + (( k + 1 ) * strideA1) + (k * strideA2) );
				p2 = oa2 + (imax * sa1) + (k * sa2);
				colmax = Math.abs( Av[ p2 ] ) + Math.abs( Av[ p2 + 1 ] );
			} else {
				colmax = 0.0;
				imax = k;
			}

			if ( maxnum( absakk, colmax ) === 0.0 ) {
				if ( info === 0 ) {
					info = k + 1;
				}
				kp = k;
				if ( k < N - 1 ) {
					Ev[ oe2 + (k * se2) ] = 0.0;
					Ev[ oe2 + (k * se2) + 1 ] = 0.0;
				}
			} else {
				if ( absakk >= ALPHA * colmax ) {
					kp = k;
				} else {
					done = false;
					while ( !done ) {
						if ( imax === k ) {
							rowmax = 0.0;
							jmax = imax;
						} else {
							jmax = k + izamax( imax - k, A, strideA2, offsetA + (imax * strideA1) + (k * strideA2) );
							p3 = oa2 + (imax * sa1) + (jmax * sa2);
							rowmax = Math.abs( Av[ p3 ] ) + Math.abs( Av[ p3 + 1 ] );
						}

						if ( imax < N - 1 ) {
							itemp = imax + 1 + izamax( N - imax - 1, A, strideA1, offsetA + (( imax + 1 ) * strideA1) + (imax * strideA2) );
							p4 = oa2 + (itemp * sa1) + (imax * sa2);
							dtemp = Math.abs( Av[ p4 ] ) + Math.abs( Av[ p4 + 1 ] );
							if ( dtemp > rowmax ) {
								rowmax = dtemp;
								jmax = itemp;
							}
						}

						p4 = oa2 + (imax * sa1) + (imax * sa2);
						if ( ( Math.abs( Av[ p4 ] ) + Math.abs( Av[ p4 + 1 ] ) ) >= ALPHA * rowmax ) {
							kp = imax;
							done = true;
						} else if ( p === jmax || rowmax <= colmax ) {
							kp = imax;
							kstep = 2;
							done = true;
						} else {
							p = imax;
							colmax = rowmax;
							imax = jmax;
						}
					}
				}

				kk = k + kstep - 1;

				// First swap for 2x2: K <-> P.
				if ( kstep === 2 && p !== k ) {
					if ( p < N - 1 ) {
						zswap( N - p - 1, A, strideA1, offsetA + (( p + 1 ) * strideA1) + (k * strideA2), A, strideA1, offsetA + (( p + 1 ) * strideA1) + (p * strideA2) );
					}
					if ( p > k + 1 ) {
						zswap( p - k - 1, A, strideA1, offsetA + (( k + 1 ) * strideA1) + (k * strideA2), A, strideA2, offsetA + (p * strideA1) + (( k + 1 ) * strideA2) );
					}
					p1 = oa2 + (k * sa1) + (k * sa2);
					p2 = oa2 + (p * sa1) + (p * sa2);
					tR = Av[ p1 ];
					tI = Av[ p1 + 1 ];
					Av[ p1 ] = Av[ p2 ];
					Av[ p1 + 1 ] = Av[ p2 + 1 ];
					Av[ p2 ] = tR;
					Av[ p2 + 1 ] = tI;
					if ( k > 0 ) {
						zswap( k, A, strideA2, offsetA + (k * strideA1), A, strideA2, offsetA + (p * strideA1) );
					}
				}

				// Second swap: KK <-> KP.
				if ( kp !== kk ) {
					if ( kp < N - 1 ) {
						zswap( N - kp - 1, A, strideA1, offsetA + (( kp + 1 ) * strideA1) + (kk * strideA2), A, strideA1, offsetA + (( kp + 1 ) * strideA1) + (kp * strideA2) );
					}
					if ( kk < N - 1 && kp > kk + 1 ) {
						zswap( kp - kk - 1, A, strideA1, offsetA + (( kk + 1 ) * strideA1) + (kk * strideA2), A, strideA2, offsetA + (kp * strideA1) + (( kk + 1 ) * strideA2) );
					}
					p1 = oa2 + (kk * sa1) + (kk * sa2);
					p2 = oa2 + (kp * sa1) + (kp * sa2);
					tR = Av[ p1 ];
					tI = Av[ p1 + 1 ];
					Av[ p1 ] = Av[ p2 ];
					Av[ p1 + 1 ] = Av[ p2 + 1 ];
					Av[ p2 ] = tR;
					Av[ p2 + 1 ] = tI;
					if ( kstep === 2 ) {
						p1 = oa2 + (( k + 1 ) * sa1) + (k * sa2);
						p2 = oa2 + (kp * sa1) + (k * sa2);
						tR = Av[ p1 ];
						tI = Av[ p1 + 1 ];
						Av[ p1 ] = Av[ p2 ];
						Av[ p1 + 1 ] = Av[ p2 + 1 ];
						Av[ p2 ] = tR;
						Av[ p2 + 1 ] = tI;
					}
					if ( k > 0 ) {
						zswap( k, A, strideA2, offsetA + (kk * strideA1), A, strideA2, offsetA + (kp * strideA1) );
					}
				}

				// Update the trailing submatrix.
				if ( kstep === 1 ) {
					if ( k < N - 1 ) {
						p1 = oa2 + (k * sa1) + (k * sa2);
						if ( ( Math.abs( Av[ p1 ] ) + Math.abs( Av[ p1 + 1 ] ) ) >= SFMIN ) {
							cmplx.divTo( CDIV, 0, 1.0, 0.0, Av[ p1 ], Av[ p1 + 1 ] );
							r1R = CDIV[ 0 ];
							r1I = CDIV[ 1 ];
							SCALAR.re = -r1R;
							SCALAR.im = -r1I;
							zsyr( uplo, N - k - 1, SCALAR, A, strideA1, offsetA + (( k + 1 ) * strideA1) + (k * strideA2), A, strideA1, strideA2, offsetA + (( k + 1 ) * strideA1) + (( k + 1 ) * strideA2) );
							SCALAR.re = r1R;
							SCALAR.im = r1I;
							zscal( N - k - 1, SCALAR, A, strideA1, offsetA + (( k + 1 ) * strideA1) + (k * strideA2) );
						} else {
							d11R = Av[ p1 ];
							d11I = Av[ p1 + 1 ];
							for ( ii = k + 1; ii < N; ii++ ) {
								p2 = oa2 + (ii * sa1) + (k * sa2);
								cmplx.divTo( CDIV, 0, Av[ p2 ], Av[ p2 + 1 ], d11R, d11I );
								Av[ p2 ] = CDIV[ 0 ];
								Av[ p2 + 1 ] = CDIV[ 1 ];
							}
							SCALAR.re = -d11R;
							SCALAR.im = -d11I;
							zsyr( uplo, N - k - 1, SCALAR, A, strideA1, offsetA + (( k + 1 ) * strideA1) + (k * strideA2), A, strideA1, strideA2, offsetA + (( k + 1 ) * strideA1) + (( k + 1 ) * strideA2) );
						}
						Ev[ oe2 + (k * se2) ] = 0.0;
						Ev[ oe2 + (k * se2) + 1 ] = 0.0;
					}
				} else if ( k < N - 2 ) {
					// 2x2 pivot block D(k..k+1).
					p1 = oa2 + (( k + 1 ) * sa1) + (k * sa2);
					d21R = Av[ p1 ];
					d21I = Av[ p1 + 1 ];

					// D11 = A(k+1,k+1) / D21
					p2 = oa2 + (( k + 1 ) * sa1) + (( k + 1 ) * sa2);
					cmplx.divTo( CDIV, 0, Av[ p2 ], Av[ p2 + 1 ], d21R, d21I );
					d11R = CDIV[ 0 ];
					d11I = CDIV[ 1 ];

					// D22 = A(k,k) / D21
					p3 = oa2 + (k * sa1) + (k * sa2);
					cmplx.divTo( CDIV, 0, Av[ p3 ], Av[ p3 + 1 ], d21R, d21I );
					d22R = CDIV[ 0 ];
					d22I = CDIV[ 1 ];

					// T = 1 / (D11*D22 - 1)
					tr = ( d11R * d22R ) - ( d11I * d22I ) - 1.0;
					ti = ( d11R * d22I ) + ( d11I * d22R );
					cmplx.divTo( CDIV, 0, 1.0, 0.0, tr, ti );
					r1R = CDIV[ 0 ];
					r1I = CDIV[ 1 ];

					for ( j = k + 2; j < N; j++ ) {
						// WK = T * (D11*A(j,k) - A(j,k+1))
						p1 = oa2 + (j * sa1) + (k * sa2);
						p2 = oa2 + (j * sa1) + (( k + 1 ) * sa2);
						tr = ( d11R * Av[ p1 ] ) - ( d11I * Av[ p1 + 1 ] ) - Av[ p2 ];
						ti = ( d11R * Av[ p1 + 1 ] ) + ( d11I * Av[ p1 ] ) - Av[ p2 + 1 ];
						wkR = ( r1R * tr ) - ( r1I * ti );
						wkI = ( r1R * ti ) + ( r1I * tr );

						// WKP1 = T * (D22*A(j,k+1) - A(j,k))
						tr = ( d22R * Av[ p2 ] ) - ( d22I * Av[ p2 + 1 ] ) - Av[ p1 ];
						ti = ( d22R * Av[ p2 + 1 ] ) + ( d22I * Av[ p2 ] ) - Av[ p1 + 1 ];
						wkp1R = ( r1R * tr ) - ( r1I * ti );
						wkp1I = ( r1R * ti ) + ( r1I * tr );

						for ( i = j; i < N; i++ ) {
							// A(i,j) = A(i,j) - (A(i,k)/D21)*WK - (A(i,k+1)/D21)*WKP1
							p3 = oa2 + (i * sa1) + (j * sa2);
							p4 = oa2 + (i * sa1) + (k * sa2);
							cmplx.divTo( CDIV, 0, Av[ p4 ], Av[ p4 + 1 ], d21R, d21I );
							Av[ p3 ] -= ( CDIV[ 0 ] * wkR ) - ( CDIV[ 1 ] * wkI );
							Av[ p3 + 1 ] -= ( CDIV[ 0 ] * wkI ) + ( CDIV[ 1 ] * wkR );
							p4 = oa2 + (i * sa1) + (( k + 1 ) * sa2);
							cmplx.divTo( CDIV, 0, Av[ p4 ], Av[ p4 + 1 ], d21R, d21I );
							Av[ p3 ] -= ( CDIV[ 0 ] * wkp1R ) - ( CDIV[ 1 ] * wkp1I );
							Av[ p3 + 1 ] -= ( CDIV[ 0 ] * wkp1I ) + ( CDIV[ 1 ] * wkp1R );
						}
						// A(j,k) = WK / D21
						cmplx.divTo( CDIV, 0, wkR, wkI, d21R, d21I );
						Av[ p1 ] = CDIV[ 0 ];
						Av[ p1 + 1 ] = CDIV[ 1 ];

						// A(j,k+1) = WKP1 / D21
						cmplx.divTo( CDIV, 0, wkp1R, wkp1I, d21R, d21I );
						Av[ p2 ] = CDIV[ 0 ];
						Av[ p2 + 1 ] = CDIV[ 1 ];
					}
				}

				if ( kstep === 2 ) {
					p1 = oa2 + (( k + 1 ) * sa1) + (k * sa2);
					Ev[ oe2 + (k * se2) ] = Av[ p1 ];
					Ev[ oe2 + (k * se2) + 1 ] = Av[ p1 + 1 ];
					Ev[ oe2 + (( k + 1 ) * se2) ] = 0.0;
					Ev[ oe2 + (( k + 1 ) * se2) + 1 ] = 0.0;
					Av[ p1 ] = 0.0;
					Av[ p1 + 1 ] = 0.0;
				}
			}

			if ( kstep === 1 ) {
				IPIV[ offsetIPIV + (k * strideIPIV) ] = kp;
			} else {
				IPIV[ offsetIPIV + (k * strideIPIV) ] = ~p;
				IPIV[ offsetIPIV + (( k + 1 ) * strideIPIV) ] = ~kp;
			}

			k += kstep;
		}
	}

	return info;
}


// EXPORTS //

export default zsytf2rk;
