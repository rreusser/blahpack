/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-depth, max-statements, max-lines-per-function, max-lines, max-params, max-len */

// MODULES //

import { copysign, hypot, maxnum, minnum, reinterpret } from '../../../util.js';
import dznrm2 from '../../../blas/dznrm2/lib/base.js';
import idamax from '../../../blas/idamax/lib/base.js';
import zaxpy from '../../../blas/zaxpy/lib/base.js';
import zcopy from '../../../blas/zcopy/lib/base.js';
import { zdotcAssign } from '../../../blas/zdotc/lib/base.js';
import zswap from '../../../blas/zswap/lib/base.js';
import zlascl from '../../zlascl/lib/base.js';
import zlassq from '../../zlassq/lib/base.js';
import zrot from '../../zrot/lib/base.js';
import mixed from '../../../mixed.js';


// VARIABLES //

// Complex scalar arguments, reused: set before the calls that read them (callees only read `.re` and `.im`)
const SCALAR = { 're': 0.0, 'im': 0.0 };

// zdotc/zdotu results: filled by zdot?Assign and read back right after the call
const DOT = new Float64Array( 2 );

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SCALE = new Float64Array( 1 );
const SUMSQ = new Float64Array( 1 );
const S_SCRATCH = new Float64Array( 2 );


// MAIN //

/**
* Pre-processor for zgesvj performing a sweep of Jacobi plane rotations.
*
* Applies Jacobi plane rotations from the right to an M-by-N complex matrix
* `A*diag(D)` in column-pivoted cyclic order. `D` is a complex N-length
* phase accumulator updated with `D(p) <- -D(q)*ompq` after each rotation.
*
* @private
* @param {('compute-v'|'apply-v'|'no-v')} jobv - `'compute-v'` to accumulate into V (RSVEC), `'apply-v'` to apply to existing MV-by-N V (APPLV), `'no-v'` otherwise
* @param {NonNegativeInteger} M - number of rows of A
* @param {NonNegativeInteger} N - number of columns of A (and size of right side of V)
* @param {Complex128Array} A - input M-by-N matrix
* @param {integer} strideA1 - stride of the first dimension of `A` (in complex elements)
* @param {integer} strideA2 - stride of the second dimension of `A` (in complex elements)
* @param {NonNegativeInteger} offsetA - starting index into `A` (in complex elements)
* @param {Complex128Array} d - N-length diagonal phase array
* @param {integer} strideD - stride length for `d` (in complex elements)
* @param {NonNegativeInteger} offsetD - starting index into `d` (in complex elements)
* @param {Float64Array} sva - N-length array of column norms `||A(:,j)||`
* @param {integer} strideSVA - stride length for `sva`
* @param {NonNegativeInteger} offsetSVA - starting index into `sva`
* @param {integer} mv - number of rows of V when `jobv='apply-v'`
* @param {Complex128Array} V - matrix used/updated when `jobv` is not `'no-v'`
* @param {integer} strideV1 - stride of the first dimension of `V` (in complex elements)
* @param {integer} strideV2 - stride of the second dimension of `V` (in complex elements)
* @param {NonNegativeInteger} offsetV - starting index into `V` (in complex elements)
* @param {number} eps - machine epsilon
* @param {number} sfmin - safe minimum
* @param {number} tol - convergence tolerance (must be > eps)
* @param {NonNegativeInteger} nsweep - number of sweeps to perform
* @param {Complex128Array} work - workspace of at least `M` complex elements (the reference's LWORK >= M)
* @param {integer} strideWork - stride length for `work` (in complex elements)
* @param {NonNegativeInteger} offsetWork - starting index into `work` (in complex elements)
* @returns {integer} info code: 0 on convergence, otherwise last completed sweep
*/
function zgsvj0( jobv, M, N, A, strideA1, strideA2, offsetA, d, strideD, offsetD, sva, strideSVA, offsetSVA, mv, V, strideV1, strideV2, offsetV, eps, sfmin, tol, nsweep, work, strideWork, offsetWork ) {
	const scale = SCALE;
	const sumsq = SUMSQ;
	let convergedSweep, pskipped, aapqMag, bailjbc, ijblsk, iswrot, mxaapq;
	let mxsinj, newDpI, newDpR, notrot, swband, thsign, aapp0, aapq1, aapqI;
	let aapqR, apoaq, aqoap, ompqI, ompqR, rotok, rsvec, temp1, theta, aapp;
	let aaqq, dotZR, dotZI, info, ap0, aq0, dp0, dq0, dqI, dqR, ibr, igl, ir1, jbc, jgl;
	let mvl, nbl, vp0, vq0, cs, sn, i, p, q, t;
	let divR, divI;

	const applv = ( jobv === 'apply-v' );
	rsvec = ( jobv === 'compute-v' );

	// Determine the available workspace length from the caller-provided buffer
	const lwork = Math.floor( ( work.length - offsetWork ) / Math.abs( strideWork ) );

	info = 0;
	if ( !( rsvec || applv || jobv === 'no-v' ) ) {
		info = -1;
	} else if ( M < 0 ) {
		info = -2;
	} else if ( N < 0 || N > M ) {
		info = -3;
	} else if ( ( rsvec || applv ) && mv < 0 ) {
		info = -14;
	} else if ( tol <= eps ) {
		info = -19;
	} else if ( nsweep < 0 ) {
		info = -22;
	} else if ( lwork < M ) {
		info = -26;
	}
	if ( info !== 0 ) {
		return info;
	}

	// Quick return: with no columns there is nothing to rotate. The reference has no such return and divides by KBL = MIN(8,N) = 0; without it the SVA(N) update would write SVA(0), an element outside the array (before `offsetSVA`).
	if ( N === 0 ) {
		return 0;
	}

	if ( rsvec ) {
		mvl = N;
	} else if ( applv ) {
		mvl = mv;
	} else {
		mvl = 0;
	}
	rsvec = rsvec || applv;

	const rooteps = Math.sqrt( eps );
	const rootsfmin = Math.sqrt( sfmin );
	const small = sfmin / eps;
	const big = 1.0 / sfmin;
	const rootbig = 1.0 / rootsfmin;
	const bigtheta = 1.0 / rooteps;
	const roottol = Math.sqrt( tol );

	const emptsw = ( N * ( N - 1 ) ) / 2;
	notrot = 0;

	swband = 0;
	const kbl = ( N > 8 ) ? 8 : N;
	nbl = ( N / kbl ) | 0;
	if ( ( nbl * kbl ) !== N ) {
		nbl += 1;
	}
	const blskip = kbl * kbl;
	const rowskip = ( kbl > 5 ) ? 5 : kbl;
	const lkahead = 1;
	pskipped = 0;
	iswrot = 0;
	mxaapq = 0.0;
	mxsinj = 0.0;
	ijblsk = 0;

	convergedSweep = false;

	// Float64 view of d for re/im access (the OMPQ phase update D(p) = -D(q)*OMPQ touches d directly; A, V, work all go through their z* helpers).
	const dv = reinterpret( d, 0 );

	const sScratch = S_SCRATCH;

	for ( i = 1; i <= nsweep; i++ ) {
		mxaapq = 0.0;
		mxsinj = 0.0;
		iswrot = 0;
		notrot = 0;
		pskipped = 0;

		for ( ibr = 1; ibr <= nbl; ibr++ ) {
			igl = ( ( ibr - 1 ) * kbl ) + 1;

			for ( ir1 = 0; ir1 <= Math.min( lkahead, nbl - ibr ); ir1++ ) {
				igl += ir1 * kbl;

				for ( p = igl; p <= Math.min( igl + kbl - 1, N - 1 ); p++ ) {
					// De Rijk's pivoting: q = argmax of sva[p..N] + p (1-based absolute)
					q = idamax( N - p + 1, sva, strideSVA, offsetSVA + ( ( p - 1 ) * strideSVA ) ) + p; // 1-based absolute

					if ( p !== q ) {
						ap0 = offsetA + ( ( p - 1 ) * strideA2 );
						aq0 = offsetA + ( ( q - 1 ) * strideA2 );
						zswap( M, A, strideA1, ap0, A, strideA1, aq0 );
						if ( rsvec ) {
							vp0 = offsetV + ( ( p - 1 ) * strideV2 );
							vq0 = offsetV + ( ( q - 1 ) * strideV2 );
							zswap( mvl, V, strideV1, vp0, V, strideV1, vq0 );
						}
						temp1 = sva[ offsetSVA + ( ( p - 1 ) * strideSVA ) ];
						sva[ offsetSVA + ( ( p - 1 ) * strideSVA ) ] = sva[ offsetSVA + ( ( q - 1 ) * strideSVA ) ];
						sva[ offsetSVA + ( ( q - 1 ) * strideSVA ) ] = temp1;

						// Swap d(p), d(q) (complex)
						dp0 = ( offsetD + ( ( p - 1 ) * strideD ) ) * 2;
						dq0 = ( offsetD + ( ( q - 1 ) * strideD ) ) * 2;
						temp1 = dv[ dp0 ];
						dv[ dp0 ] = dv[ dq0 ];
						dv[ dq0 ] = temp1;
						temp1 = dv[ dp0 + 1 ];
						dv[ dp0 + 1 ] = dv[ dq0 + 1 ];
						dv[ dq0 + 1 ] = temp1;
					}
					ap0 = offsetA + ( ( p - 1 ) * strideA2 );
					dp0 = ( offsetD + ( ( p - 1 ) * strideD ) ) * 2;

					if ( ir1 === 0 ) {
						if ( sva[ offsetSVA + ( ( p - 1 ) * strideSVA ) ] < rootbig && sva[ offsetSVA + ( ( p - 1 ) * strideSVA ) ] > rootsfmin ) {
							sva[ offsetSVA + ( ( p - 1 ) * strideSVA ) ] = dznrm2( M, A, strideA1, ap0 );
						} else {
							scale[ 0 ] = 0.0;
							sumsq[ 0 ] = 1.0;
							zlassq( M, A, strideA1, ap0, scale, sumsq );
							sva[ offsetSVA + ( ( p - 1 ) * strideSVA ) ] = scale[ 0 ] * Math.sqrt( sumsq[ 0 ] );
						}
						aapp = sva[ offsetSVA + ( ( p - 1 ) * strideSVA ) ];
					} else {
						aapp = sva[ offsetSVA + ( ( p - 1 ) * strideSVA ) ];
					}

					if ( aapp > 0.0 ) {
						pskipped = 0;

						for ( q = p + 1; q <= Math.min( igl + kbl - 1, N ); q++ ) {
							aaqq = sva[ offsetSVA + ( ( q - 1 ) * strideSVA ) ];
							if ( aaqq > 0.0 ) {
								aapp0 = aapp;
								aq0 = offsetA + ( ( q - 1 ) * strideA2 );
								dq0 = ( offsetD + ( ( q - 1 ) * strideD ) ) * 2;

								// Safe Gram-matrix computation.

								// Compute AAPQ = conj(A(:,p))^T * A(:,q) / (aaqq*aapp) avoiding overflow.

								// Preserve Fortran's exact order of operations (two sequential divides)

								// To match reference rounding.
								if ( aaqq >= 1.0 ) {
									rotok = ( small * aapp ) <= aaqq;
									if ( aapp < ( big / aaqq ) ) {
										zdotcAssign( M, A, strideA1, ap0, A, strideA1, aq0, DOT, 0 );
										dotZR = DOT[ 0 ];
										dotZI = DOT[ 1 ];
										divR = mixed.rdivRe( dotZR, dotZI, aaqq );
										divI = mixed.rdivIm( dotZR, dotZI, aaqq );
										aapqR = mixed.rdivRe( divR, divI, aapp );
										aapqI = mixed.rdivIm( divR, divI, aapp );
									} else {
										zcopy( M, A, strideA1, ap0, work, strideWork, offsetWork );
										zlascl( 'general', 0, 0, aapp, 1.0, M, 1, work, strideWork, strideWork, offsetWork );
										zdotcAssign( M, work, strideWork, offsetWork, A, strideA1, aq0, DOT, 0 );
										dotZR = DOT[ 0 ];
										dotZI = DOT[ 1 ];
										aapqR = mixed.rdivRe( dotZR, dotZI, aaqq );
										aapqI = mixed.rdivIm( dotZR, dotZI, aaqq );
									}
								} else {
									rotok = aapp <= ( aaqq / small );
									if ( aapp > ( small / aaqq ) ) {
										zdotcAssign( M, A, strideA1, ap0, A, strideA1, aq0, DOT, 0 );
										dotZR = DOT[ 0 ];
										dotZI = DOT[ 1 ];
										divR = mixed.rdivRe( dotZR, dotZI, aapp );
										divI = mixed.rdivIm( dotZR, dotZI, aapp );
										aapqR = mixed.rdivRe( divR, divI, aaqq );
										aapqI = mixed.rdivIm( divR, divI, aaqq );
									} else {
										zcopy( M, A, strideA1, aq0, work, strideWork, offsetWork );
										zlascl( 'general', 0, 0, aaqq, 1.0, M, 1, work, strideWork, strideWork, offsetWork );
										zdotcAssign( M, A, strideA1, ap0, work, strideWork, offsetWork, DOT, 0 );
										dotZR = DOT[ 0 ];
										dotZI = DOT[ 1 ];
										aapqR = mixed.rdivRe( dotZR, dotZI, aapp );
										aapqI = mixed.rdivIm( dotZR, dotZI, aapp );
									}
								}

								// aapq1 = -|aapq| (real)
								aapqMag = hypot( aapqR, aapqI );
								aapq1 = -aapqMag;
								mxaapq = maxnum( mxaapq, -aapq1 );

								// To rotate or not to rotate
								if ( aapqMag > tol ) {
									// Ompq = aapq / |aapq|
									ompqR = mixed.rdivRe( aapqR, aapqI, aapqMag );
									ompqI = mixed.rdivIm( aapqR, aapqI, aapqMag );

									if ( ir1 === 0 ) {
										notrot = 0;
										pskipped = 0;
										iswrot += 1;
									}

									if ( rotok ) {
										aqoap = aaqq / aapp;
										apoaq = aapp / aaqq;
										theta = -0.5 * Math.abs( aqoap - apoaq ) / aapq1;

										if ( Math.abs( theta ) > bigtheta ) {
											t = 0.5 / theta;
											cs = 1.0;
											// CONJG(OMPQ)*T => sine for zrot is (conj(ompq))*t
											sScratch[ 0 ] = mixed.rmulRe( t, ompqR, -ompqI );
											sScratch[ 1 ] = mixed.rmulIm( t, ompqR, -ompqI );
											zrot( M, A, strideA1, ap0, A, strideA1, aq0, cs, sScratch );
											if ( rsvec ) {
												vp0 = offsetV + ( ( p - 1 ) * strideV2 );
												vq0 = offsetV + ( ( q - 1 ) * strideV2 );

												// Recompute sScratch (same value, but explicit)
												sScratch[ 0 ] = mixed.rmulRe( t, ompqR, -ompqI );
												sScratch[ 1 ] = mixed.rmulIm( t, ompqR, -ompqI );
												zrot( mvl, V, strideV1, vp0, V, strideV1, vq0, cs, sScratch );
											}
											sva[ offsetSVA + ( ( q - 1 ) * strideSVA ) ] = aaqq * Math.sqrt( maxnum( 0.0, 1.0 + ( t * apoaq * aapq1 ) ) );
											aapp *= Math.sqrt( maxnum( 0.0, 1.0 - ( t * aqoap * aapq1 ) ) );
											mxsinj = maxnum( mxsinj, Math.abs( t ) );
										} else {
											// Choose correct signum for theta and rotate
											thsign = -copysign( 1.0, aapq1 );
											t = 1.0 / ( theta + ( thsign * Math.sqrt( 1.0 + ( theta * theta ) ) ) );
											cs = Math.sqrt( 1.0 / ( 1.0 + ( t * t ) ) );
											sn = t * cs;
											mxsinj = maxnum( mxsinj, Math.abs( sn ) );
											sva[ offsetSVA + ( ( q - 1 ) * strideSVA ) ] = aaqq * Math.sqrt( maxnum( 0.0, 1.0 + ( t * apoaq * aapq1 ) ) );
											aapp *= Math.sqrt( maxnum( 0.0, 1.0 - ( t * aqoap * aapq1 ) ) );

											// CONJG(OMPQ)*SN
											sScratch[ 0 ] = mixed.rmulRe( sn, ompqR, -ompqI );
											sScratch[ 1 ] = mixed.rmulIm( sn, ompqR, -ompqI );
											zrot( M, A, strideA1, ap0, A, strideA1, aq0, cs, sScratch );
											if ( rsvec ) {
												vp0 = offsetV + ( ( p - 1 ) * strideV2 );
												vq0 = offsetV + ( ( q - 1 ) * strideV2 );
												sScratch[ 0 ] = mixed.rmulRe( sn, ompqR, -ompqI );
												sScratch[ 1 ] = mixed.rmulIm( sn, ompqR, -ompqI );
												zrot( mvl, V, strideV1, vp0, V, strideV1, vq0, cs, sScratch );
											}
										}
										// D(p) = -D(q) * OMPQ  (complex)
										dqR = dv[ dq0 ];
										dqI = dv[ dq0 + 1 ];
										newDpR = ( dqR * ompqR ) - ( dqI * ompqI );
										newDpI = ( dqR * ompqI ) + ( dqI * ompqR );
										dv[ dp0 ] = -newDpR;
										dv[ dp0 + 1 ] = -newDpI;
									} else {
										// Modified Gram-Schmidt-like transformation: A(:,q) <- A(:,q) - aapq * A(:,p) (scaled)
										zcopy( M, A, strideA1, ap0, work, strideWork, offsetWork );
										zlascl( 'general', 0, 0, aapp, 1.0, M, 1, work, strideWork, strideWork, offsetWork );
										zlascl( 'general', 0, 0, aaqq, 1.0, M, 1, A, strideA1, strideA2, aq0 );

										// Zaxpy with -aapq
										SCALAR.re = -aapqR;
										SCALAR.im = -aapqI;
										zaxpy( M, SCALAR, work, strideWork, offsetWork, A, strideA1, aq0 );
										zlascl( 'general', 0, 0, 1.0, aaqq, M, 1, A, strideA1, strideA2, aq0 );
										sva[ offsetSVA + ( ( q - 1 ) * strideSVA ) ] = aaqq * Math.sqrt( maxnum( 0.0, 1.0 - ( aapq1 * aapq1 ) ) );
										mxsinj = maxnum( mxsinj, sfmin );
									}

									// In case of cancellation in updating sva(q), sva(p), recompute.
									if ( Math.pow( sva[ offsetSVA + ( ( q - 1 ) * strideSVA ) ] / aaqq, 2 ) <= rooteps ) {
										if ( aaqq < rootbig && aaqq > rootsfmin ) {
											sva[ offsetSVA + ( ( q - 1 ) * strideSVA ) ] = dznrm2( M, A, strideA1, aq0 );
										} else {
											scale[ 0 ] = 0.0;
											sumsq[ 0 ] = 1.0;
											zlassq( M, A, strideA1, aq0, scale, sumsq );
											sva[ offsetSVA + ( ( q - 1 ) * strideSVA ) ] = scale[ 0 ] * Math.sqrt( sumsq[ 0 ] );
										}
									}
									if ( ( aapp / aapp0 ) <= rooteps ) {
										if ( aapp < rootbig && aapp > rootsfmin ) {
											aapp = dznrm2( M, A, strideA1, ap0 );
										} else {
											scale[ 0 ] = 0.0;
											sumsq[ 0 ] = 1.0;
											zlassq( M, A, strideA1, ap0, scale, sumsq );
											aapp = scale[ 0 ] * Math.sqrt( sumsq[ 0 ] );
										}
										sva[ offsetSVA + ( ( p - 1 ) * strideSVA ) ] = aapp;
									}
								} else {
									// A(:,p) and A(:,q) already numerically orthogonal
									if ( ir1 === 0 ) {
										notrot += 1;
									}
									pskipped += 1;
								}
							} else {
								// A(:,q) is zero column
								if ( ir1 === 0 ) {
									notrot += 1;
								}
								pskipped += 1;
							}

							if ( i <= swband && pskipped > rowskip ) {
								if ( ir1 === 0 ) {
									aapp = -aapp;
								}
								notrot = 0;
								break;
							}
						} // q-loop

						sva[ offsetSVA + ( ( p - 1 ) * strideSVA ) ] = aapp;
					} else {
						sva[ offsetSVA + ( ( p - 1 ) * strideSVA ) ] = aapp;
						if ( ir1 === 0 && aapp === 0.0 ) {
							notrot += Math.min( igl + kbl - 1, N ) - p;
						}
					}
				} // p-loop
			} // ir1-loop

			// Off-diagonal blocks
			igl = ( ( ibr - 1 ) * kbl ) + 1;

			bailjbc = false;
			for ( jbc = ibr + 1; jbc <= nbl; jbc++ ) {
				jgl = ( ( jbc - 1 ) * kbl ) + 1;
				ijblsk = 0;
				for ( p = igl; p <= Math.min( igl + kbl - 1, N ); p++ ) {
					aapp = sva[ offsetSVA + ( ( p - 1 ) * strideSVA ) ];
					if ( aapp > 0.0 ) {
						pskipped = 0;
						ap0 = offsetA + ( ( p - 1 ) * strideA2 );
						dp0 = ( offsetD + ( ( p - 1 ) * strideD ) ) * 2;

						for ( q = jgl; q <= Math.min( jgl + kbl - 1, N ); q++ ) {
							aaqq = sva[ offsetSVA + ( ( q - 1 ) * strideSVA ) ];
							if ( aaqq > 0.0 ) {
								aapp0 = aapp;
								aq0 = offsetA + ( ( q - 1 ) * strideA2 );
								dq0 = ( offsetD + ( ( q - 1 ) * strideD ) ) * 2;

								// Safe Gram-matrix computation
								if ( aaqq >= 1.0 ) {
									if ( aapp >= aaqq ) {
										rotok = ( small * aapp ) <= aaqq;
									} else {
										rotok = ( small * aaqq ) <= aapp;
									}
									if ( aapp < ( big / aaqq ) ) {
										zdotcAssign( M, A, strideA1, ap0, A, strideA1, aq0, DOT, 0 );
										dotZR = DOT[ 0 ];
										dotZI = DOT[ 1 ];
										divR = mixed.rdivRe( dotZR, dotZI, aaqq );
										divI = mixed.rdivIm( dotZR, dotZI, aaqq );
										aapqR = mixed.rdivRe( divR, divI, aapp );
										aapqI = mixed.rdivIm( divR, divI, aapp );
									} else {
										zcopy( M, A, strideA1, ap0, work, strideWork, offsetWork );
										zlascl( 'general', 0, 0, aapp, 1.0, M, 1, work, strideWork, strideWork, offsetWork );
										zdotcAssign( M, work, strideWork, offsetWork, A, strideA1, aq0, DOT, 0 );
										dotZR = DOT[ 0 ];
										dotZI = DOT[ 1 ];
										aapqR = mixed.rdivRe( dotZR, dotZI, aaqq );
										aapqI = mixed.rdivIm( dotZR, dotZI, aaqq );
									}
								} else {
									if ( aapp >= aaqq ) {
										rotok = aapp <= ( aaqq / small );
									} else {
										rotok = aaqq <= ( aapp / small );
									}
									if ( aapp > ( small / aaqq ) ) {
										// Fortran: ( ZDOTC / MAX(aaqq,aapp) ) / MIN(aaqq,aapp)
										zdotcAssign( M, A, strideA1, ap0, A, strideA1, aq0, DOT, 0 );
										dotZR = DOT[ 0 ];
										dotZI = DOT[ 1 ];
										divR = mixed.rdivRe( dotZR, dotZI, maxnum( aaqq, aapp ) );
										divI = mixed.rdivIm( dotZR, dotZI, maxnum( aaqq, aapp ) );
										aapqR = mixed.rdivRe( divR, divI, minnum( aaqq, aapp ) );
										aapqI = mixed.rdivIm( divR, divI, minnum( aaqq, aapp ) );
									} else {
										zcopy( M, A, strideA1, aq0, work, strideWork, offsetWork );
										zlascl( 'general', 0, 0, aaqq, 1.0, M, 1, work, strideWork, strideWork, offsetWork );
										zdotcAssign( M, A, strideA1, ap0, work, strideWork, offsetWork, DOT, 0 );
										dotZR = DOT[ 0 ];
										dotZI = DOT[ 1 ];
										aapqR = mixed.rdivRe( dotZR, dotZI, aapp );
										aapqI = mixed.rdivIm( dotZR, dotZI, aapp );
									}
								}

								aapqMag = hypot( aapqR, aapqI );
								aapq1 = -aapqMag;
								mxaapq = maxnum( mxaapq, -aapq1 );

								if ( aapqMag > tol ) {
									ompqR = mixed.rdivRe( aapqR, aapqI, aapqMag );
									ompqI = mixed.rdivIm( aapqR, aapqI, aapqMag );
									notrot = 0;
									pskipped = 0;
									iswrot += 1;

									if ( rotok ) {
										aqoap = aaqq / aapp;
										apoaq = aapp / aaqq;
										theta = -0.5 * Math.abs( aqoap - apoaq ) / aapq1;
										if ( aaqq > aapp0 ) {
											theta = -theta;
										}

										if ( Math.abs( theta ) > bigtheta ) {
											t = 0.5 / theta;
											cs = 1.0;
											sScratch[ 0 ] = mixed.rmulRe( t, ompqR, -ompqI );
											sScratch[ 1 ] = mixed.rmulIm( t, ompqR, -ompqI );
											zrot( M, A, strideA1, ap0, A, strideA1, aq0, cs, sScratch );
											if ( rsvec ) {
												vp0 = offsetV + ( ( p - 1 ) * strideV2 );
												vq0 = offsetV + ( ( q - 1 ) * strideV2 );
												sScratch[ 0 ] = mixed.rmulRe( t, ompqR, -ompqI );
												sScratch[ 1 ] = mixed.rmulIm( t, ompqR, -ompqI );
												zrot( mvl, V, strideV1, vp0, V, strideV1, vq0, cs, sScratch );
											}
											sva[ offsetSVA + ( ( q - 1 ) * strideSVA ) ] = aaqq * Math.sqrt( maxnum( 0.0, 1.0 + ( t * apoaq * aapq1 ) ) );
											aapp *= Math.sqrt( maxnum( 0.0, 1.0 - ( t * aqoap * aapq1 ) ) );
											mxsinj = maxnum( mxsinj, Math.abs( t ) );
										} else {
											thsign = -copysign( 1.0, aapq1 );
											if ( aaqq > aapp0 ) {
												thsign = -thsign;
											}
											t = 1.0 / ( theta + ( thsign * Math.sqrt( 1.0 + ( theta * theta ) ) ) );
											cs = Math.sqrt( 1.0 / ( 1.0 + ( t * t ) ) );
											sn = t * cs;
											mxsinj = maxnum( mxsinj, Math.abs( sn ) );
											sva[ offsetSVA + ( ( q - 1 ) * strideSVA ) ] = aaqq * Math.sqrt( maxnum( 0.0, 1.0 + ( t * apoaq * aapq1 ) ) );
											aapp *= Math.sqrt( maxnum( 0.0, 1.0 - ( t * aqoap * aapq1 ) ) );

											sScratch[ 0 ] = mixed.rmulRe( sn, ompqR, -ompqI );
											sScratch[ 1 ] = mixed.rmulIm( sn, ompqR, -ompqI );
											zrot( M, A, strideA1, ap0, A, strideA1, aq0, cs, sScratch );
											if ( rsvec ) {
												vp0 = offsetV + ( ( p - 1 ) * strideV2 );
												vq0 = offsetV + ( ( q - 1 ) * strideV2 );
												sScratch[ 0 ] = mixed.rmulRe( sn, ompqR, -ompqI );
												sScratch[ 1 ] = mixed.rmulIm( sn, ompqR, -ompqI );
												zrot( mvl, V, strideV1, vp0, V, strideV1, vq0, cs, sScratch );
											}
										}
										// D(p) = -D(q) * OMPQ
										dqR = dv[ dq0 ];
										dqI = dv[ dq0 + 1 ];
										newDpR = ( dqR * ompqR ) - ( dqI * ompqI );
										newDpI = ( dqR * ompqI ) + ( dqI * ompqR );
										dv[ dp0 ] = -newDpR;
										dv[ dp0 + 1 ] = -newDpI;
									} else if ( aapp > aaqq ) {
										// Modified Gram-Schmidt: subtract aapq*A(:,p) from A(:,q)
										zcopy( M, A, strideA1, ap0, work, strideWork, offsetWork );
										zlascl( 'general', 0, 0, aapp, 1.0, M, 1, work, strideWork, strideWork, offsetWork );
										zlascl( 'general', 0, 0, aaqq, 1.0, M, 1, A, strideA1, strideA2, aq0 );
										SCALAR.re = -aapqR;
										SCALAR.im = -aapqI;
										zaxpy( M, SCALAR, work, strideWork, offsetWork, A, strideA1, aq0 );
										zlascl( 'general', 0, 0, 1.0, aaqq, M, 1, A, strideA1, strideA2, aq0 );
										sva[ offsetSVA + ( ( q - 1 ) * strideSVA ) ] = aaqq * Math.sqrt( maxnum( 0.0, 1.0 - ( aapq1 * aapq1 ) ) );
										mxsinj = maxnum( mxsinj, sfmin );
									} else {
										// Modified Gram-Schmidt: subtract conj(aapq)*A(:,q) from A(:,p)
										zcopy( M, A, strideA1, aq0, work, strideWork, offsetWork );
										zlascl( 'general', 0, 0, aaqq, 1.0, M, 1, work, strideWork, strideWork, offsetWork );
										zlascl( 'general', 0, 0, aapp, 1.0, M, 1, A, strideA1, strideA2, ap0 );

										// CONJG(AAPQ) = (aapqR, -aapqI); -CONJG(AAPQ) = (-aapqR, aapqI)
										SCALAR.re = -aapqR;
										SCALAR.im = aapqI;
										zaxpy( M, SCALAR, work, strideWork, offsetWork, A, strideA1, ap0 );
										zlascl( 'general', 0, 0, 1.0, aapp, M, 1, A, strideA1, strideA2, ap0 );
										sva[ offsetSVA + ( ( p - 1 ) * strideSVA ) ] = aapp * Math.sqrt( maxnum( 0.0, 1.0 - ( aapq1 * aapq1 ) ) );
										mxsinj = maxnum( mxsinj, sfmin );
									}

									// Recompute sva(q), sva(p) in case of cancellation.
									// Note: Fortran uses (sva(q)/aaqq_old)**2 here (squared); diagonal block above uses unsquared.
									if ( Math.pow( sva[ offsetSVA + ( ( q - 1 ) * strideSVA ) ] / aaqq, 2 ) <= rooteps ) {
										if ( aaqq < rootbig && aaqq > rootsfmin ) {
											sva[ offsetSVA + ( ( q - 1 ) * strideSVA ) ] = dznrm2( M, A, strideA1, aq0 );
										} else {
											scale[ 0 ] = 0.0;
											sumsq[ 0 ] = 1.0;
											zlassq( M, A, strideA1, aq0, scale, sumsq );
											sva[ offsetSVA + ( ( q - 1 ) * strideSVA ) ] = scale[ 0 ] * Math.sqrt( sumsq[ 0 ] );
										}
									}
									if ( Math.pow( aapp / aapp0, 2 ) <= rooteps ) {
										if ( aapp < rootbig && aapp > rootsfmin ) {
											aapp = dznrm2( M, A, strideA1, ap0 );
										} else {
											scale[ 0 ] = 0.0;
											sumsq[ 0 ] = 1.0;
											zlassq( M, A, strideA1, ap0, scale, sumsq );
											aapp = scale[ 0 ] * Math.sqrt( sumsq[ 0 ] );
										}
										sva[ offsetSVA + ( ( p - 1 ) * strideSVA ) ] = aapp;
									}
								} else {
									notrot += 1;
									pskipped += 1;
									ijblsk += 1;
								}
							} else {
								notrot += 1;
								pskipped += 1;
								ijblsk += 1;
							}

							if ( i <= swband && ijblsk >= blskip ) {
								sva[ offsetSVA + ( ( p - 1 ) * strideSVA ) ] = aapp;
								notrot = 0;
								bailjbc = true;
								break;
							}
							if ( i <= swband && pskipped > rowskip ) {
								aapp = -aapp;
								notrot = 0;
								break;
							}
						} // q-loop (2200)
						if ( bailjbc ) {
							break;
						}
						sva[ offsetSVA + ( ( p - 1 ) * strideSVA ) ] = aapp;
					} else {
						if ( aapp === 0.0 ) {
							notrot += Math.min( jgl + kbl - 1, N ) - jgl + 1;
						}
						if ( aapp < 0.0 ) {
							notrot = 0;
						}
					}
				} // p-loop (2100)
				if ( bailjbc ) {
					break;
				}
			} // jbc-loop

			// Label 2011 — absolute value of sva entries in this ibr block
			for ( p = igl; p <= Math.min( igl + kbl - 1, N ); p++ ) {
				sva[ offsetSVA + ( ( p - 1 ) * strideSVA ) ] = Math.abs( sva[ offsetSVA + ( ( p - 1 ) * strideSVA ) ] );
			}
		} // ibr-loop

		// Update sva(N)
		ap0 = offsetA + ( ( N - 1 ) * strideA2 );
		if ( sva[ offsetSVA + ( ( N - 1 ) * strideSVA ) ] < rootbig && sva[ offsetSVA + ( ( N - 1 ) * strideSVA ) ] > rootsfmin ) {
			sva[ offsetSVA + ( ( N - 1 ) * strideSVA ) ] = dznrm2( M, A, strideA1, ap0 );
		} else {
			scale[ 0 ] = 0.0;
			sumsq[ 0 ] = 1.0;
			zlassq( M, A, strideA1, ap0, scale, sumsq );
			sva[ offsetSVA + ( ( N - 1 ) * strideSVA ) ] = scale[ 0 ] * Math.sqrt( sumsq[ 0 ] );
		}

		// Steering: update swband if mxaapq small or few rotations
		if ( i < swband && ( mxaapq <= roottol || iswrot <= N ) ) {
			swband = i;
		}
		if ( i > swband + 1 && mxaapq < Math.sqrt( N ) * tol && ( N * mxaapq * mxsinj ) < tol ) {
			convergedSweep = true;
			break;
		}
		if ( notrot >= emptsw ) {
			convergedSweep = true;
			break;
		}
	} // i-loop

	if ( convergedSweep ) {
		info = 0;
	} else {
		info = nsweep - 1;
	}

	// Sort SVA() and reorder D, A, V accordingly.
	for ( p = 1; p <= N - 1; p++ ) {
		q = idamax( N - p + 1, sva, strideSVA, offsetSVA + ( ( p - 1 ) * strideSVA ) ) + p;
		if ( p !== q ) {
			temp1 = sva[ offsetSVA + ( ( p - 1 ) * strideSVA ) ];
			sva[ offsetSVA + ( ( p - 1 ) * strideSVA ) ] = sva[ offsetSVA + ( ( q - 1 ) * strideSVA ) ];
			sva[ offsetSVA + ( ( q - 1 ) * strideSVA ) ] = temp1;
			dp0 = ( offsetD + ( ( p - 1 ) * strideD ) ) * 2;
			dq0 = ( offsetD + ( ( q - 1 ) * strideD ) ) * 2;
			temp1 = dv[ dp0 ];
			dv[ dp0 ] = dv[ dq0 ];
			dv[ dq0 ] = temp1;
			temp1 = dv[ dp0 + 1 ];
			dv[ dp0 + 1 ] = dv[ dq0 + 1 ];
			dv[ dq0 + 1 ] = temp1;
			zswap( M, A, strideA1, offsetA + ( ( p - 1 ) * strideA2 ), A, strideA1, offsetA + ( ( q - 1 ) * strideA2 ) );
			if ( rsvec ) {
				zswap( mvl, V, strideV1, offsetV + ( ( p - 1 ) * strideV2 ), V, strideV1, offsetV + ( ( q - 1 ) * strideV2 ) );
			}
		}
	}

	return info;
}


// EXPORTS //

export default zgsvj0;
