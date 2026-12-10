/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth, max-statements */

// MODULES //

import dgemm from '../../../blas/dgemm/lib/base.js';
import dscal from '../../../blas/dscal/lib/base.js';
import dlacpy from '../../dlacpy/lib/base.js';
import dlaset from '../../dlaset/lib/base.js';
import dtgsy2 from '../../dtgsy2/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';


// VARIABLES //

const ZERO = 0.0;
const ONE = 1.0;

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SCALV_DTGSYL = new Float64Array( 1 );
const DSUMV_DTGSYL = new Float64Array( 1 );
const DSCLV_DTGSYL = new Float64Array( 1 );
const PQV_DTGSYL = new Int32Array( 1 );


// MAIN //

/**
* Solves the generalized Sylvester equation: A·R - L·B = scale·C (1) D·R - L·E = scale·F.
*
*   A·R - L·B = scale·C        (1)
*   D·R - L·E = scale·F
*
* or the transposed system (TRANS='transpose'):
*   Aᵀ·R + Dᵀ·L = scale·C    (3)
*   -R·Bᵀ - L·Eᵀ = scale·F
*
* where (A,D), (B,E), C, F are matrix pencils. (A,D) and (B,E) are in
* generalized real Schur form.
*
* @private
* @param {('no-transpose'|'transpose')} trans - 'no-transpose' or 'transpose'
* @param {integer} ijob - job selector (0-4)
* @param {NonNegativeInteger} M - number of rows
* @param {NonNegativeInteger} N - number of columns
* @param {Float64Array} A - M-by-M upper quasi-triangular
* @param {integer} strideA1 - stride of the first dimension of A
* @param {integer} strideA2 - stride of the second dimension of A
* @param {NonNegativeInteger} offsetA - starting index for A
* @param {Float64Array} B - N-by-N upper quasi-triangular
* @param {integer} strideB1 - stride of the first dimension of B
* @param {integer} strideB2 - stride of the second dimension of B
* @param {NonNegativeInteger} offsetB - starting index for B
* @param {Float64Array} C - M-by-N right-hand side / solution
* @param {integer} strideC1 - stride of the first dimension of C
* @param {integer} strideC2 - stride of the second dimension of C
* @param {NonNegativeInteger} offsetC - starting index for C
* @param {Float64Array} D - M-by-M upper triangular
* @param {integer} strideD1 - stride of the first dimension of D
* @param {integer} strideD2 - stride of the second dimension of D
* @param {NonNegativeInteger} offsetD - starting index for D
* @param {Float64Array} E - N-by-N upper triangular
* @param {integer} strideE1 - stride of the first dimension of E
* @param {integer} strideE2 - stride of the second dimension of E
* @param {NonNegativeInteger} offsetE - starting index for E
* @param {Float64Array} F - M-by-N right-hand side / solution
* @param {integer} strideF1 - stride of the first dimension of F
* @param {integer} strideF2 - stride of the second dimension of F
* @param {NonNegativeInteger} offsetF - starting index for F
* @param {Float64Array} scale - output: scale[0]
* @param {Float64Array} dif - output: dif[0] (for ijob >= 1)
* @param {Float64Array} WORK - workspace of length at least `max(1, 2*M*N)` when `trans = 'no-transpose'` and `ijob` is 1 or 2 (two contiguous M-by-N blocks), otherwise 1; base.js never allocates
* @param {integer} strideWork - stride for WORK (must be 1; workspace is contiguous)
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @param {Int32Array} IWORK - caller-owned integer workspace of at least `M+N+6` elements; base.js never allocates
* @param {integer} strideIWork - stride for IWORK
* @param {NonNegativeInteger} offsetIWork - starting index for IWORK
* @returns {integer} info - 0 if successful
*/
function dtgsyl( trans, ijob, M, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, C, strideC1, strideC2, offsetC, D, strideD1, strideD2, offsetD, E, strideE1, strideE2, offsetE, F, strideF1, strideF2, offsetF, scale, dif, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork ) {
	let dscale, scaloc, scale2 = NaN, iround, isolve, ifunc, linfo, info, ppqq, dsum;
	let is, ie, js, je, mb, nb, pq, p, q, i, j, k;

	info = 0;
	const notran = ( trans === 'no-transpose' );

	// Quick return
	if ( M === 0 || N === 0 ) {
		scale[ 0 ] = 1.0;
		if ( notran && ijob !== 0 ) {
			dif[ 0 ] = 0.0;
		}
		return info;
	}

	// Determine optimal block sizes MB and NB.
	mb = ilaenv( 2, 'DTGSYL', trans.charAt( 0 ).toUpperCase(), M, N, -1, -1 );
	nb = ilaenv( 5, 'DTGSYL', trans.charAt( 0 ).toUpperCase(), M, N, -1, -1 );

	isolve = 1;
	ifunc = 0;
	if ( notran ) {
		if ( ijob >= 3 ) {
			ifunc = ijob - 2;
			dlaset( 'all', M, N, ZERO, ZERO, C, strideC1, strideC2, offsetC );
			dlaset( 'all', M, N, ZERO, ZERO, F, strideF1, strideF2, offsetF );
		} else if ( ijob >= 1 ) {
			isolve = 2;
		}
	}

	// Scalar output wrappers
	const SCALV = SCALV_DTGSYL;
	const DSUMV = DSUMV_DTGSYL;
	DSUMV[ 0 ] = 0.0;
	const DSCLV = DSCLV_DTGSYL;
	DSCLV[ 0 ] = 0.0;
	const PQV = PQV_DTGSYL;

	// Partition the caller-owned workspace: W holds two contiguous M-by-N
	// blocks (indexed [0:M*N] and [M*N:2*M*N]). base.js never allocates — the
	// caller (wrapper/ndarray) owns and sizes the buffer.
	const W = ( offsetWork === 0 ) ? WORK : WORK.subarray( offsetWork );

	// Check if unblocked path is sufficient
	if ( ( mb <= 1 && nb <= 1 ) || ( mb >= M && nb >= N ) ) {
		// Use unblocked code
		for ( iround = 0; iround < isolve; iround++ ) {
			DSCLV[ 0 ] = ZERO;
			DSUMV[ 0 ] = ONE;
			PQV[ 0 ] = 0;
			dtgsy2( trans, ifunc, M, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, C, strideC1, strideC2, offsetC, D, strideD1, strideD2, offsetD, E, strideE1, strideE2, offsetE, F, strideF1, strideF2, offsetF, SCALV, DSUMV, DSCLV, IWORK, strideIWork, offsetIWork, PQV);
			scale[ 0 ] = SCALV[ 0 ];
			dscale = DSCLV[ 0 ];
			dsum = DSUMV[ 0 ];
			pq = PQV[ 0 ];

			if ( dscale !== ZERO ) {
				if ( ijob === 1 || ijob === 3 ) {
					dif[ 0 ] = Math.sqrt( 2.0 * M * N ) / ( dscale * Math.sqrt( dsum ) );
				} else {
					dif[ 0 ] = Math.sqrt( pq ) / ( dscale * Math.sqrt( dsum ) );
				}
			}

			if ( isolve === 2 && iround === 0 ) {
				if ( notran ) {
					ifunc = ijob;
				}
				scale2 = scale[ 0 ];

				dlacpy( 'all', M, N, C, strideC1, strideC2, offsetC, W, 1, M, 0 );
				dlacpy( 'all', M, N, F, strideF1, strideF2, offsetF, W, 1, M, M * N );
				dlaset( 'all', M, N, ZERO, ZERO, C, strideC1, strideC2, offsetC );
				dlaset( 'all', M, N, ZERO, ZERO, F, strideF1, strideF2, offsetF );
			} else if ( isolve === 2 && iround === 1 ) {
				dlacpy( 'all', M, N, W, 1, M, 0, C, strideC1, strideC2, offsetC );
				dlacpy( 'all', M, N, W, 1, M, M * N, F, strideF1, strideF2, offsetF );
				scale[ 0 ] = scale2;
			}
		}
		return info;
	}

	// Blocked path: partition A into P row blocks and B into Q-P column blocks
	p = 0;
	i = 0;
	while ( i < M ) {
		IWORK[ offsetIWork + ( p * strideIWork ) ] = i;
		p += 1;
		i += mb;

		// The reference leaves the loop once its 1-based `I` reaches `M` (`IF( I.GE.M )`), so a last single row joins the previous block:
		if ( i >= M - 1 ) {
			break;
		}
		if ( A[ offsetA + ( i * strideA1 ) + ( ( i - 1 ) * strideA2 ) ] !== ZERO ) {
			i += 1;
		}
	}
	IWORK[ offsetIWork + ( p * strideIWork ) ] = M;
	if ( IWORK[ offsetIWork + ( ( p - 1 ) * strideIWork ) ] === M ) {
		p -= 1;
	}

	q = p;
	j = 0;
	while ( j < N ) {
		q += 1;
		IWORK[ offsetIWork + ( q * strideIWork ) ] = j;
		j += nb;

		// As for `A` (`IF( J.GE.N )`): a last single column joins the previous block.
		if ( j >= N - 1 ) {
			break;
		}
		if ( B[ offsetB + ( j * strideB1 ) + ( ( j - 1 ) * strideB2 ) ] !== ZERO ) {
			j += 1;
		}
	}
	IWORK[ offsetIWork + ( ( q + 1 ) * strideIWork ) ] = N;
	if ( IWORK[ offsetIWork + ( q * strideIWork ) ] === N ) {
		q -= 1;
	}

	if ( notran ) {
		for ( iround = 0; iround < isolve; iround++ ) {
			DSCLV[ 0 ] = ZERO;
			DSUMV[ 0 ] = ONE;
			pq = 0;
			scale[ 0 ] = ONE;

			for ( j = p + 1; j <= q; j++ ) {
				js = IWORK[ offsetIWork + ( j * strideIWork ) ];
				je = IWORK[ offsetIWork + ( ( j + 1 ) * strideIWork ) ] - 1;
				nb = je - js + 1;

				for ( i = p - 1; i >= 0; i-- ) {
					is = IWORK[ offsetIWork + ( i * strideIWork ) ];
					ie = IWORK[ offsetIWork + ( ( i + 1 ) * strideIWork ) ] - 1;
					mb = ie - is + 1;
					ppqq = 0;
					PQV[ 0 ] = 0;
					linfo = dtgsy2( trans, ifunc, mb, nb, A, strideA1, strideA2, offsetA + ( is * strideA1 ) + ( is * strideA2 ), B, strideB1, strideB2, offsetB + ( js * strideB1 ) + ( js * strideB2 ), C, strideC1, strideC2, offsetC + ( is * strideC1 ) + ( js * strideC2 ), D, strideD1, strideD2, offsetD + ( is * strideD1 ) + ( is * strideD2 ), E, strideE1, strideE2, offsetE + ( js * strideE1 ) + ( js * strideE2 ), F, strideF1, strideF2, offsetF + ( is * strideF1 ) + ( js * strideF2 ), SCALV, DSUMV, DSCLV, IWORK, strideIWork, offsetIWork + ( ( q + 2 ) * strideIWork ), PQV);
					if ( linfo > 0 ) {
						info = linfo;
					}
					scaloc = SCALV[ 0 ];
					ppqq = PQV[ 0 ];
					pq += ppqq;

					if ( scaloc !== ONE ) {
						for ( k = 0; k < js; k++ ) {
							dscal( M, scaloc, C, strideC1, offsetC + ( k * strideC2 ) );
							dscal( M, scaloc, F, strideF1, offsetF + ( k * strideF2 ) );
						}
						for ( k = js; k <= je; k++ ) {
							dscal( is, scaloc, C, strideC1, offsetC + ( k * strideC2 ) );
							dscal( is, scaloc, F, strideF1, offsetF + ( k * strideF2 ) );
						}
						for ( k = js; k <= je; k++ ) {
							dscal( M - ie - 1, scaloc, C, strideC1, offsetC + ( ( ie + 1 ) * strideC1 ) + ( k * strideC2 ) );
							dscal( M - ie - 1, scaloc, F, strideF1, offsetF + ( ( ie + 1 ) * strideF1 ) + ( k * strideF2 ) );
						}
						for ( k = je + 1; k < N; k++ ) {
							dscal( M, scaloc, C, strideC1, offsetC + ( k * strideC2 ) );
							dscal( M, scaloc, F, strideF1, offsetF + ( k * strideF2 ) );
						}
						scale[ 0 ] *= scaloc;
					}

					// Update C and F
					if ( i > 0 ) {
						dgemm( 'no-transpose', 'no-transpose', is, nb, mb, -ONE, A, strideA1, strideA2, offsetA + ( is * strideA2 ), C, strideC1, strideC2, offsetC + ( is * strideC1 ) + ( js * strideC2 ), ONE, C, strideC1, strideC2, offsetC + ( js * strideC2 ) );
						dgemm( 'no-transpose', 'no-transpose', is, nb, mb, -ONE, D, strideD1, strideD2, offsetD + ( is * strideD2 ), C, strideC1, strideC2, offsetC + ( is * strideC1 ) + ( js * strideC2 ), ONE, F, strideF1, strideF2, offsetF + ( js * strideF2 ) );
					}
					if ( j < q ) {
						dgemm( 'no-transpose', 'no-transpose', mb, N - je - 1, nb, ONE, F, strideF1, strideF2, offsetF + ( is * strideF1 ) + ( js * strideF2 ), B, strideB1, strideB2, offsetB + ( js * strideB1 ) + ( ( je + 1 ) * strideB2 ), ONE, C, strideC1, strideC2, offsetC + ( is * strideC1 ) + ( ( je + 1 ) * strideC2 ) );
						dgemm( 'no-transpose', 'no-transpose', mb, N - je - 1, nb, ONE, F, strideF1, strideF2, offsetF + ( is * strideF1 ) + ( js * strideF2 ), E, strideE1, strideE2, offsetE + ( js * strideE1 ) + ( ( je + 1 ) * strideE2 ), ONE, F, strideF1, strideF2, offsetF + ( is * strideF1 ) + ( ( je + 1 ) * strideF2 ) );
					}
				}
			}

			dscale = DSCLV[ 0 ];
			dsum = DSUMV[ 0 ];
			if ( dscale !== ZERO ) {
				if ( ijob === 1 || ijob === 3 ) {
					dif[ 0 ] = Math.sqrt( 2.0 * M * N ) / ( dscale * Math.sqrt( dsum ) );
				} else {
					dif[ 0 ] = Math.sqrt( pq ) / ( dscale * Math.sqrt( dsum ) );
				}
			}

			if ( isolve === 2 && iround === 0 ) {
				if ( notran ) {
					ifunc = ijob;
				}
				scale2 = scale[ 0 ];
				dlacpy( 'all', M, N, C, strideC1, strideC2, offsetC, W, 1, M, 0 );
				dlacpy( 'all', M, N, F, strideF1, strideF2, offsetF, W, 1, M, M * N );
				dlaset( 'all', M, N, ZERO, ZERO, C, strideC1, strideC2, offsetC );
				dlaset( 'all', M, N, ZERO, ZERO, F, strideF1, strideF2, offsetF );
			} else if ( isolve === 2 && iround === 1 ) {
				dlacpy( 'all', M, N, W, 1, M, 0, C, strideC1, strideC2, offsetC );
				dlacpy( 'all', M, N, W, 1, M, M * N, F, strideF1, strideF2, offsetF );
				scale[ 0 ] = scale2;
			}
		}
	} else {
		// Transposed system
		scale[ 0 ] = ONE;

		for ( i = 0; i < p; i++ ) {
			is = IWORK[ offsetIWork + ( i * strideIWork ) ];
			ie = IWORK[ offsetIWork + ( ( i + 1 ) * strideIWork ) ] - 1;
			mb = ie - is + 1;

			for ( j = q; j >= p + 1; j-- ) {
				js = IWORK[ offsetIWork + ( j * strideIWork ) ];
				je = IWORK[ offsetIWork + ( ( j + 1 ) * strideIWork ) ] - 1;
				nb = je - js + 1;

				PQV[ 0 ] = 0;
				linfo = dtgsy2( trans, ifunc, mb, nb, A, strideA1, strideA2, offsetA + ( is * strideA1 ) + ( is * strideA2 ), B, strideB1, strideB2, offsetB + ( js * strideB1 ) + ( js * strideB2 ), C, strideC1, strideC2, offsetC + ( is * strideC1 ) + ( js * strideC2 ), D, strideD1, strideD2, offsetD + ( is * strideD1 ) + ( is * strideD2 ), E, strideE1, strideE2, offsetE + ( js * strideE1 ) + ( js * strideE2 ), F, strideF1, strideF2, offsetF + ( is * strideF1 ) + ( js * strideF2 ), SCALV, DSUMV, DSCLV, IWORK, strideIWork, offsetIWork + ( ( q + 2 ) * strideIWork ), PQV);
				if ( linfo > 0 ) {
					info = linfo;
				}
				scaloc = SCALV[ 0 ];

				if ( scaloc !== ONE ) {
					for ( k = 0; k < js; k++ ) {
						dscal( M, scaloc, C, strideC1, offsetC + ( k * strideC2 ) );
						dscal( M, scaloc, F, strideF1, offsetF + ( k * strideF2 ) );
					}
					for ( k = js; k <= je; k++ ) {
						dscal( is, scaloc, C, strideC1, offsetC + ( k * strideC2 ) );
						dscal( is, scaloc, F, strideF1, offsetF + ( k * strideF2 ) );
					}
					for ( k = js; k <= je; k++ ) {
						dscal( M - ie - 1, scaloc, C, strideC1, offsetC + ( ( ie + 1 ) * strideC1 ) + ( k * strideC2 ) );
						dscal( M - ie - 1, scaloc, F, strideF1, offsetF + ( ( ie + 1 ) * strideF1 ) + ( k * strideF2 ) );
					}
					for ( k = je + 1; k < N; k++ ) {
						dscal( M, scaloc, C, strideC1, offsetC + ( k * strideC2 ) );
						dscal( M, scaloc, F, strideF1, offsetF + ( k * strideF2 ) );
					}
					scale[ 0 ] *= scaloc;
				}

				if ( j > p + 1 ) {
					dgemm( 'no-transpose', 'transpose', mb, js, nb, ONE, C, strideC1, strideC2, offsetC + ( is * strideC1 ) + ( js * strideC2 ), B, strideB1, strideB2, offsetB + ( js * strideB2 ), ONE, F, strideF1, strideF2, offsetF + ( is * strideF1 ) );
					dgemm( 'no-transpose', 'transpose', mb, js, nb, ONE, F, strideF1, strideF2, offsetF + ( is * strideF1 ) + ( js * strideF2 ), E, strideE1, strideE2, offsetE + ( js * strideE2 ), ONE, F, strideF1, strideF2, offsetF + ( is * strideF1 ) );
				}
				if ( i < p - 1 ) {
					dgemm( 'transpose', 'no-transpose', M - ie - 1, nb, mb, -ONE, A, strideA1, strideA2, offsetA + ( is * strideA1 ) + ( ( ie + 1 ) * strideA2 ), C, strideC1, strideC2, offsetC + ( is * strideC1 ) + ( js * strideC2 ), ONE, C, strideC1, strideC2, offsetC + ( ( ie + 1 ) * strideC1 ) + ( js * strideC2 ) );
					dgemm( 'transpose', 'no-transpose', M - ie - 1, nb, mb, -ONE, D, strideD1, strideD2, offsetD + ( is * strideD1 ) + ( ( ie + 1 ) * strideD2 ), F, strideF1, strideF2, offsetF + ( is * strideF1 ) + ( js * strideF2 ), ONE, C, strideC1, strideC2, offsetC + ( ( ie + 1 ) * strideC1 ) + ( js * strideC2 ) );
				}
			}
		}
	}

	return info;
}


// EXPORTS //

export default dtgsyl;
