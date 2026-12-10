/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth, max-statements, max-lines-per-function, no-mixed-operators */

// MODULES //

import { maxnum, minnum } from '../../../util.js';
import ddot from '../../../blas/ddot/lib/base.js';
import dnrm2 from '../../../blas/dnrm2/lib/base.js';
import dgemv from '../../../blas/dgemv/lib/strided.js';
import dlamch from '../../dlamch/lib/base.js';
import dlapy2 from '../../dlapy2/lib/base.js';
import dlacpy from '../../dlacpy/lib/base.js';
import dlag2 from '../../dlag2/lib/base.js';
import dtgexc from '../../dtgexc/lib/base.js';
import dtgsyl from '../../dtgsyl/lib/base.js';


// VARIABLES //

const DIFDRI = 3;
const ZERO = 0.0;
const ONE = 1.0;
const TWO = 2.0;
const FOUR = 4.0;

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const IFST_OUT = new Int32Array( 1 );
const ILST_OUT = new Int32Array( 1 );
const SCALE1 = new Float64Array( 1 );
const SCALE2 = new Float64Array( 1 );
const WR1 = new Float64Array( 1 );
const WR2 = new Float64Array( 1 );
const WI = new Float64Array( 1 );
const SCALE_ARR = new Float64Array( 1 );
const DIF_ARR = new Float64Array( 1 );
const DUMMY_Q = new Float64Array( 1 );
const DUMMY_Z = new Float64Array( 1 );


// MAIN //

/**
* Estimates reciprocal condition numbers for specified eigenvalues and/or eigenvectors of a matrix pair (A,B) in generalized real Schur canonical form.
*
* @private
* @param {('eigenvalues'|'eigenvectors'|'both')} job - `'eigenvalues'`, `'eigenvectors'`, or `'both'`
* @param {('all'|'selected')} howmny - `'all'` or `'selected'`
* @param {Uint8Array} SELECT - selection array (used when howmny='selected')
* @param {integer} strideSELECT - stride length for `SELECT`
* @param {NonNegativeInteger} offsetSELECT - starting index for `SELECT`
* @param {NonNegativeInteger} N - order of the matrix pair
* @param {Float64Array} A - upper quasi-triangular matrix A
* @param {integer} strideA1 - stride of the first dimension of `A`
* @param {integer} strideA2 - stride of the second dimension of `A`
* @param {NonNegativeInteger} offsetA - starting index for `A`
* @param {Float64Array} B - upper triangular matrix B
* @param {integer} strideB1 - stride of the first dimension of `B`
* @param {integer} strideB2 - stride of the second dimension of `B`
* @param {NonNegativeInteger} offsetB - starting index for `B`
* @param {Float64Array} VL - left eigenvectors
* @param {integer} strideVL1 - stride of the first dimension of `VL`
* @param {integer} strideVL2 - stride of the second dimension of `VL`
* @param {NonNegativeInteger} offsetVL - starting index for `VL`
* @param {Float64Array} VR - right eigenvectors
* @param {integer} strideVR1 - stride of the first dimension of `VR`
* @param {integer} strideVR2 - stride of the second dimension of `VR`
* @param {NonNegativeInteger} offsetVR - starting index for `VR`
* @param {Float64Array} s - output reciprocal condition numbers of eigenvalues
* @param {integer} strideS - stride length for `s`
* @param {NonNegativeInteger} offsetS - starting index for `s`
* @param {Float64Array} DIF - output estimated reciprocal condition numbers of eigenvectors
* @param {integer} strideDIF - stride length for `DIF`
* @param {NonNegativeInteger} offsetDIF - starting index for `DIF`
* @param {NonNegativeInteger} mm - number of elements available in s and DIF
* @param {Int32Array} M - output: M[0] = number of elements of s and/or DIF used
* @param {Float64Array} WORK - workspace
* @param {integer} strideWork - stride length for `WORK`
* @param {NonNegativeInteger} offsetWork - starting index for `WORK`
* @param {Int32Array} IWORK - integer workspace
* @param {integer} strideIWork - stride length for `IWORK`
* @param {NonNegativeInteger} offsetIWork - starting index for `IWORK`
* @returns {integer} info (0 = success, negative = illegal argument)
*/
function dtgsna( job, howmny, SELECT, strideSELECT, offsetSELECT, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, VL, strideVL1, strideVL2, offsetVL, VR, strideVR1, strideVR2, offsetVR, s, strideS, offsetS, DIF, strideDIF, offsetDIF, mm, M, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork ) {
	const ifstOut = IFST_OUT;
	const ilstOut = ILST_OUT;
	const scale1 = SCALE1;
	const scale2 = SCALE2;
	scale2[ 0 ] = 0.0;
	const wr1 = WR1;
	const wr2 = WR2;
	const wi = WI;
	let alphai, alphar, alprqt, lwmin, tmprr, tmpri, tmpii, tmpir;
	let uhavi, uhbvi, root1, root2, pair, rnrm, lnrm, uhav, uhbv, cond;
	let beta, ierr, ifst, ilst, ks, c1, c2, n1, n2, iz, m, k, i;

	const wantbh = ( job === 'both' );
	const wants = ( job === 'eigenvalues' ) || wantbh;
	const wantdf = ( job === 'eigenvectors' ) || wantbh;

	const somcon = ( howmny === 'selected' );

	// Caller owns the workspace; derive the available length from the provided array.
	const lwork = Math.floor( ( WORK.length - offsetWork ) / Math.abs( strideWork ) );

	const lquery = ( lwork === -1 );

	if ( !wants && !wantdf ) {
		return -1;
	}
	if ( howmny !== 'all' && !somcon ) {
		return -2;
	}
	if ( N < 0 ) {
		return -4;
	}
	// Count selected eigenvalues
	if ( somcon ) {
		m = 0;
		pair = false;
		for ( k = 0; k < N; k++ ) {
			if ( pair ) {
				pair = false;
			} else if ( k < N - 1 ) {
				if ( A[ offsetA + ( k + 1 ) * strideA1 + k * strideA2 ] === ZERO ) {
					if ( SELECT[ offsetSELECT + k * strideSELECT ] ) {
						m += 1;
					}
				} else {
					pair = true;
					if ( SELECT[ offsetSELECT + k * strideSELECT ] || SELECT[ offsetSELECT + ( k + 1 ) * strideSELECT ] ) {
						m += 2;
					}
				}
			} else if ( SELECT[ offsetSELECT + ( N - 1 ) * strideSELECT ] ) {
				m += 1;
			}
		}
	} else {
		m = N;
	}
	M[ 0 ] = m;

	if ( N === 0 ) {
		lwmin = 1;
	} else if ( job === 'eigenvectors' || job === 'both' ) {
		lwmin = ( 2 * N * ( N + 2 ) ) + 16;
	} else {
		lwmin = N;
	}
	WORK[ offsetWork ] = lwmin;

	if ( mm < m ) {
		return -15;
	}
	if ( lwork < lwmin && !lquery ) {
		return -18;
	}

	if ( lquery ) {
		return 0;
	}

	if ( N === 0 ) {
		return 0;
	}

	const eps = dlamch( 'precision' );
	const smlnum = dlamch( 'safe-minimum' ) / eps;
	ks = 0; // 0-based index into s / DIF
	pair = false;

	// Allocate small scalar arrays for dtgsyl outputs
	const scaleArr = SCALE_ARR;
	const difArr = DIF_ARR;
	const dummyQ = DUMMY_Q;
	dummyQ[ 0 ] = 0.0;
	const dummyZ = DUMMY_Z;
	dummyZ[ 0 ] = 0.0;

	for ( k = 0; k < N; k++ ) {
		// Determine whether A(k+1,k) is non-zero
		if ( pair ) {
			pair = false;
			continue; // eslint-disable-line no-continue
		} else if ( k < N - 1 ) {
			pair = ( A[ offsetA + ( k + 1 ) * strideA1 + k * strideA2 ] !== ZERO );
		}

		// Skip if not selected
		if ( somcon ) {
			if ( pair ) {
				if ( !SELECT[ offsetSELECT + k * strideSELECT ] && !SELECT[ offsetSELECT + ( k + 1 ) * strideSELECT ] ) {
					continue; // eslint-disable-line no-continue
				}
			} else if ( !SELECT[ offsetSELECT + k * strideSELECT ] ) {
				continue; // eslint-disable-line no-continue
			}
		}

		if ( wants ) {
			if ( pair ) {
				// Complex eigenvalue pair
				rnrm = dlapy2(dnrm2( N, VR, strideVR1, offsetVR + ks * strideVR2 ), dnrm2( N, VR, strideVR1, offsetVR + ( ks + 1 ) * strideVR2 ));
				lnrm = dlapy2(dnrm2( N, VL, strideVL1, offsetVL + ks * strideVL2 ), dnrm2( N, VL, strideVL1, offsetVL + ( ks + 1 ) * strideVL2 ));

				// WORK := A * VR(:,ks)
				dgemv( 'no-transpose', N, N, ONE, A, strideA1, strideA2, offsetA, VR, strideVR1, offsetVR + ks * strideVR2, ZERO, WORK, strideWork, offsetWork );
				tmprr = ddot( N, WORK, strideWork, offsetWork, VL, strideVL1, offsetVL + ks * strideVL2 );
				tmpri = ddot( N, WORK, strideWork, offsetWork, VL, strideVL1, offsetVL + ( ks + 1 ) * strideVL2 );

				// WORK := A * VR(:,ks+1)
				dgemv( 'no-transpose', N, N, ONE, A, strideA1, strideA2, offsetA, VR, strideVR1, offsetVR + ( ks + 1 ) * strideVR2, ZERO, WORK, strideWork, offsetWork );
				tmpii = ddot( N, WORK, strideWork, offsetWork, VL, strideVL1, offsetVL + ( ks + 1 ) * strideVL2 );
				tmpir = ddot( N, WORK, strideWork, offsetWork, VL, strideVL1, offsetVL + ks * strideVL2 );
				uhav = tmprr + tmpii;
				uhavi = tmpir - tmpri;

				// WORK := B * VR(:,ks)
				dgemv( 'no-transpose', N, N, ONE, B, strideB1, strideB2, offsetB, VR, strideVR1, offsetVR + ks * strideVR2, ZERO, WORK, strideWork, offsetWork );
				tmprr = ddot( N, WORK, strideWork, offsetWork, VL, strideVL1, offsetVL + ks * strideVL2 );
				tmpri = ddot( N, WORK, strideWork, offsetWork, VL, strideVL1, offsetVL + ( ks + 1 ) * strideVL2 );

				// WORK := B * VR(:,ks+1)
				dgemv( 'no-transpose', N, N, ONE, B, strideB1, strideB2, offsetB, VR, strideVR1, offsetVR + ( ks + 1 ) * strideVR2, ZERO, WORK, strideWork, offsetWork );
				tmpii = ddot( N, WORK, strideWork, offsetWork, VL, strideVL1, offsetVL + ( ks + 1 ) * strideVL2 );
				tmpir = ddot( N, WORK, strideWork, offsetWork, VL, strideVL1, offsetVL + ks * strideVL2 );
				uhbv = tmprr + tmpii;
				uhbvi = tmpir - tmpri;
				uhav = dlapy2( uhav, uhavi );
				uhbv = dlapy2( uhbv, uhbvi );
				cond = dlapy2( uhav, uhbv );
				s[ offsetS + ks * strideS ] = cond / ( rnrm * lnrm );
				s[ offsetS + ( ks + 1 ) * strideS ] = s[ offsetS + ks * strideS ];
			} else {
				// Real eigenvalue
				rnrm = dnrm2( N, VR, strideVR1, offsetVR + ks * strideVR2 );
				lnrm = dnrm2( N, VL, strideVL1, offsetVL + ks * strideVL2 );
				dgemv( 'no-transpose', N, N, ONE, A, strideA1, strideA2, offsetA, VR, strideVR1, offsetVR + ks * strideVR2, ZERO, WORK, strideWork, offsetWork );
				uhav = ddot( N, WORK, strideWork, offsetWork, VL, strideVL1, offsetVL + ks * strideVL2 );
				dgemv( 'no-transpose', N, N, ONE, B, strideB1, strideB2, offsetB, VR, strideVR1, offsetVR + ks * strideVR2, ZERO, WORK, strideWork, offsetWork );
				uhbv = ddot( N, WORK, strideWork, offsetWork, VL, strideVL1, offsetVL + ks * strideVL2 );
				cond = dlapy2( uhav, uhbv );
				if ( cond === ZERO ) {
					s[ offsetS + ks * strideS ] = -ONE;
				} else {
					s[ offsetS + ks * strideS ] = cond / ( rnrm * lnrm );
				}
			}
		}

		if ( wantdf ) {
			if ( N === 1 ) {
				DIF[ offsetDIF + ks * strideDIF ] = dlapy2( A[ offsetA ], B[ offsetB ] );
				if ( pair ) {
					ks += 1;
				}
				ks += 1;
				continue; // eslint-disable-line no-continue
			}

			alprqt = ONE;
			cond = ZERO;
			if ( pair ) {
				// Copy 2x2 diagonal blocks of A and B into WORK (contiguous, 2x2 col-major, ld=2)
				WORK[ offsetWork + 0 ] = A[ offsetA + k * strideA1 + k * strideA2 ];
				WORK[ offsetWork + 1 ] = A[ offsetA + ( k + 1 ) * strideA1 + k * strideA2 ];
				WORK[ offsetWork + 2 ] = A[ offsetA + k * strideA1 + ( k + 1 ) * strideA2 ];
				WORK[ offsetWork + 3 ] = A[ offsetA + ( k + 1 ) * strideA1 + ( k + 1 ) * strideA2 ];
				WORK[ offsetWork + 4 ] = B[ offsetB + k * strideB1 + k * strideB2 ];
				WORK[ offsetWork + 5 ] = B[ offsetB + ( k + 1 ) * strideB1 + k * strideB2 ];
				WORK[ offsetWork + 6 ] = B[ offsetB + k * strideB1 + ( k + 1 ) * strideB2 ];
				WORK[ offsetWork + 7 ] = B[ offsetB + ( k + 1 ) * strideB1 + ( k + 1 ) * strideB2 ];

				// Call dlag2 on the 2x2 pair (WORK[0..3]=A, WORK[4..7]=B, both col-major ld=2)
				dlag2( WORK, 1, 2, offsetWork, WORK, 1, 2, offsetWork + 4, smlnum * eps, scale1, scale2, wr1, wr2, wi );
				beta = scale1[ 0 ];
				alphar = wr1[ 0 ];
				alphai = wi[ 0 ];

				c1 = TWO * ( ( alphar * alphar ) + ( alphai * alphai ) + ( beta * beta ) );
				c2 = FOUR * beta * beta * alphai * alphai;
				root1 = c1 + Math.sqrt( ( c1 * c1 ) - ( 4.0 * c2 ) );
				root1 /= TWO;
				root2 = c2 / root1;
				cond = minnum( Math.sqrt( root1 ), Math.sqrt( root2 ) );
			}

			// Copy A and B into WORK (N x N col-major, ld=N) and WORK(N*N..) similarly
			dlacpy( 'all', N, N, A, strideA1, strideA2, offsetA, WORK, 1, N, offsetWork );
			dlacpy( 'all', N, N, B, strideB1, strideB2, offsetB, WORK, 1, N, offsetWork + ( N * N ) );

			ifst = k; // 0-based
			ilst = 0;

			// Reorder the pair so the (k..) block moves to position 0
			ifstOut[ 0 ] = ifst;
			ilstOut[ 0 ] = ilst;
			ierr = dtgexc( false, false, N, WORK, 1, N, offsetWork, WORK, 1, N, offsetWork + ( N * N ), dummyQ, 1, 1, 0, dummyZ, 1, 1, 0, ifstOut, ilstOut, WORK, 1, offsetWork + ( 2 * N * N ) );

			if ( ierr > 0 ) {
				DIF[ offsetDIF + ks * strideDIF ] = ZERO;
			} else {
				n1 = 1;
				if ( WORK[ offsetWork + 1 ] !== ZERO ) {
					n1 = 2;
				}
				n2 = N - n1;
				if ( n2 === 0 ) {
					DIF[ offsetDIF + ks * strideDIF ] = cond;
				} else {
					i = N * N; // offset to second N*N block (B copy)
					iz = ( 2 * N * N ) + 1; // workspace offset for dtgsyl (matches Fortran WORK(IZ+1))

					// dtgsyl: solve generalized Sylvester; computes DIF estimate
					scaleArr[ 0 ] = ZERO;
					difArr[ 0 ] = ZERO;
					dtgsyl('no-transpose', DIFDRI, n2, n1, WORK, 1, N, offsetWork + ( N * n1 ) + n1, WORK, 1, N, offsetWork, WORK, 1, N, offsetWork + n1, WORK, 1, N, offsetWork + ( N * n1 ) + n1 + i, WORK, 1, N, offsetWork + i, WORK, 1, N, offsetWork + n1 + i, scaleArr, difArr, WORK, 1, offsetWork + iz, IWORK, strideIWork, offsetIWork);
					DIF[ offsetDIF + ks * strideDIF ] = difArr[ 0 ];

					if ( pair ) {
						DIF[ offsetDIF + ks * strideDIF ] = minnum( maxnum( ONE, alprqt ) * DIF[ offsetDIF + ks * strideDIF ], cond );
					}
				}
			}
			if ( pair ) {
				DIF[ offsetDIF + ( ks + 1 ) * strideDIF ] = DIF[ offsetDIF + ks * strideDIF ];
			}
		}
		if ( pair ) {
			ks += 1;
		}
		ks += 1;
	}

	WORK[ offsetWork ] = lwmin;
	return 0;
}


// EXPORTS //

export default dtgsna;
