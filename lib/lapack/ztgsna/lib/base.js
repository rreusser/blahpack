/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params */

// MODULES //

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret, hypot } from '../../../util.js';
import dlapy2 from '../../dlapy2/lib/base.js';
import dznrm2 from '../../../blas/dznrm2/lib/base.js';
import { zdotcAssign } from '../../../blas/zdotc/lib/base.js';
import zgemv from '../../../blas/zgemv/lib/base.js';
import zlacpy from '../../zlacpy/lib/base.js';
import ztgexc from '../../ztgexc/lib/base.js';
import ztgsyl from '../../ztgsyl/lib/base.js';


// VARIABLES //

// zdotc/zdotu results: filled by zdot?Assign and read back right after the call
const DOT = new Float64Array( 2 );

const ZERO = 0.0;
const ONE = 1.0;
const IDIFJB = 3;

const CONE = new Complex128( ONE, ZERO );
const CZERO = new Complex128( ZERO, ZERO );

const dummyQ = new Complex128Array( 1 ); // scratch, zeroed where it was allocated
const dummyZ = new Complex128Array( 1 ); // scratch, zeroed where it was allocated

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const ILST_OUT = new Int32Array( 1 );
const SCALE_V = new Float64Array( 1 );
const DIF_V = new Float64Array( 1 );


// FUNCTIONS //

/**
* Returns the reference's LWMIN, which is also what its workspace query returns: 1 for `N = 0`, `2N^2` for `job` `'eigenvectors'` or `'both'` (copies of A and B), and `N` for `'eigenvalues'`.
*
* @private
* @param {string} job - `'eigenvalues'`, `'eigenvectors'` or `'both'`
* @param {NonNegativeInteger} N - order of A and B
* @returns {PositiveInteger} WORK length (complex elements)
*/
function computeOptimalWorkSize( job, N ) {
	if ( N === 0 ) {
		return 1;
	}
	if ( job === 'eigenvectors' || job === 'both' ) {
		return 2 * N * N;
	}
	return N;
}


// MAIN //

/**
* Estimates reciprocal condition numbers for specified eigenvalues and/or right eigenvectors of a complex matrix pair (A,B) in generalized Schur form.
*
* ## Notes
*
* -   `job`: `'eigenvalues'` (reciprocal cond nums of eigenvalues → s), `'eigenvectors'` (reciprocal cond nums of eigenvectors → DIF), `'both'`.
* -   `howmny`: `'all'` (all eigenpairs) or `'selected'` (selected via SELECT).
* -   SELECT is a boolean array (truthy/falsy).
* -   A, B, VL, VR are Complex128Array.
* -   s, DIF are Float64Array.
* -   WORK (caller-provided complex workspace) and IWORK (caller-provided
*     integer workspace) supply the `ztgsyl`/`ztgexc` scratch used by the
*     eigenvector-condition (DIF) path; see the wrapper for the required sizes.
* -   Returns `{ info, m }`.
*
* @private
* @param {('eigenvalues'|'eigenvectors'|'both')} job - one of `'eigenvalues'`, `'eigenvectors'`, `'both'`
* @param {('all'|'selected')} howmny - one of `'all'`, `'selected'`
* @param {Uint8Array} SELECT - boolean selection array (length N)
* @param {integer} strideSELECT - stride for SELECT
* @param {NonNegativeInteger} offsetSELECT - offset for SELECT
* @param {NonNegativeInteger} N - matrix order
* @param {Complex128Array} A - N-by-N upper triangular matrix (generalized Schur form)
* @param {integer} strideA1 - stride of dim 1 of A (complex elements)
* @param {integer} strideA2 - stride of dim 2 of A (complex elements)
* @param {NonNegativeInteger} offsetA - complex offset for A
* @param {Complex128Array} B - N-by-N upper triangular matrix
* @param {integer} strideB1 - stride of dim 1 of B (complex elements)
* @param {integer} strideB2 - stride of dim 2 of B (complex elements)
* @param {NonNegativeInteger} offsetB - complex offset for B
* @param {Complex128Array} VL - left eigenvectors (N-by-MM)
* @param {integer} strideVL1 - stride of dim 1 of VL (complex elements)
* @param {integer} strideVL2 - stride of dim 2 of VL (complex elements)
* @param {NonNegativeInteger} offsetVL - complex offset for VL
* @param {Complex128Array} VR - right eigenvectors (N-by-MM)
* @param {integer} strideVR1 - stride of dim 1 of VR (complex elements)
* @param {integer} strideVR2 - stride of dim 2 of VR (complex elements)
* @param {NonNegativeInteger} offsetVR - complex offset for VR
* @param {Float64Array} s - output: reciprocal eigenvalue condition numbers
* @param {integer} strideS - stride for s
* @param {NonNegativeInteger} offsetS - offset for s
* @param {Float64Array} DIF - output: reciprocal eigenvector condition numbers
* @param {integer} strideDIF - stride for DIF
* @param {NonNegativeInteger} offsetDIF - offset for DIF
* @param {NonNegativeInteger} mm - number of columns of VL/VR
* @param {Int32Array} M - input/output (length-1 array): (ignored; returned)
* @param {Complex128Array} WORK - caller-provided complex workspace (contiguous; the DIF path uses `2*N*N` elements from `offsetWork`, as the reference's LWORK >= 2*N*N)
* @param {integer} strideWork - workspace stride
* @param {NonNegativeInteger} offsetWork - workspace offset
* @param {Int32Array} IWORK - caller-provided integer workspace (the DIF path uses `N+2` elements (ztgsyl's `M+N+2`) from `offsetIWork`)
* @param {integer} strideIWork - workspace stride
* @param {NonNegativeInteger} offsetIWork - workspace offset
* @returns {integer} status code (0 = success)
*/
function ztgsna( job, howmny, SELECT, strideSELECT, offsetSELECT, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, VL, strideVL1, strideVL2, offsetVL, VR, strideVR1, strideVR2, offsetVR, s, strideS, offsetS, DIF, strideDIF, offsetDIF, mm, M, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork ) {
	const ilstOut = ILST_OUT;
	let ia11, ib11, ifst, ilst, yhaxR, yhaxI, yhbxR, yhbxI, cond, lnrm, rnrm;
	let ierr, cnt, res, aa, bb, ks, n1, n2, k;

	const wantbh = ( job === 'both' );
	const wants = ( job === 'eigenvalues' || wantbh );
	const wantdf = ( job === 'eigenvectors' || wantbh );
	const somcon = ( howmny === 'selected' );

	// Count selected eigenvalues (compute M):
	if ( somcon ) {
		cnt = 0;
		for ( k = 0; k < N; k++ ) {
			if ( SELECT[ offsetSELECT + ( k * strideSELECT ) ] ) {
				cnt += 1;
			}
		}
		M[ 0 ] = cnt;
	} else {
		M[ 0 ] = N;
	}

	if ( N === 0 ) {
		return 0;
	}


	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );

	// Fixed-size scratch for the ztgexc/ztgsyl scalar outputs and the unused
	// Q/Z accumulators (wantq=wantz=false); these are bookkeeping arrays, not
	// problem-sized workspace:
	const scaleV = SCALE_V;
	scaleV[ 0 ] = 0.0;
	const difV = DIF_V;
	difV[ 0 ] = 0.0;
	reinterpret( dummyQ, 0 ).fill( 0.0 );
	reinterpret( dummyZ, 0 ).fill( 0.0 );

	ks = 0;
	for ( k = 0; k < N; k++ ) {
		if ( somcon ) {
			if ( !SELECT[ offsetSELECT + ( k * strideSELECT ) ] ) {
				continue; // eslint-disable-line no-continue
			}
		}

		// Eigenvalue condition number:
		if ( wants ) {
			// RNRM = ||VR(:,ks)||_2, LNRM = ||VL(:,ks)||_2:
			rnrm = dznrm2( N, VR, strideVR1, offsetVR + ( ks * strideVR2 ) );
			lnrm = dznrm2( N, VL, strideVL1, offsetVL + ( ks * strideVL2 ) );

			// WORK = A * VR(:,ks); YHAX = VL(:,ks)^H * WORK = zdotc(WORK, VL):
			zgemv( 'no-transpose', N, N, CONE, A, strideA1, strideA2, offsetA, VR, strideVR1, offsetVR + ( ks * strideVR2 ), CZERO, WORK, strideWork, offsetWork );
			zdotcAssign( N, WORK, strideWork, offsetWork, VL, strideVL1, offsetVL + ( ks * strideVL2 ), DOT, 0 );
			yhaxR = DOT[ 0 ];
			yhaxI = DOT[ 1 ];

			// WORK = B * VR(:,ks); YHBX = VL(:,ks)^H * WORK:
			zgemv( 'no-transpose', N, N, CONE, B, strideB1, strideB2, offsetB, VR, strideVR1, offsetVR + ( ks * strideVR2 ), CZERO, WORK, strideWork, offsetWork );
			zdotcAssign( N, WORK, strideWork, offsetWork, VL, strideVL1, offsetVL + ( ks * strideVL2 ), DOT, 0 );
			yhbxR = DOT[ 0 ];
			yhbxI = DOT[ 1 ];

			cond = dlapy2( hypot( yhaxR, yhaxI ), hypot( yhbxR, yhbxI ) );
			if ( cond === ZERO ) {
				s[ offsetS + ( ks * strideS ) ] = -ONE;
			} else {
				s[ offsetS + ( ks * strideS ) ] = cond / ( rnrm * lnrm );
			}
		}

		// Eigenvector condition number:
		if ( wantdf ) {
			if ( N === 1 ) {
				ia11 = offsetA * 2;
				ib11 = offsetB * 2;
				// DIF = DLAPY2( ABS( A(1,1) ), ABS( B(1,1) ) ): complex ABS is hypot, not DLAPY2
				aa = hypot( Av[ ia11 ], Av[ ia11 + 1 ] );
				bb = hypot( Bv[ ib11 ], Bv[ ib11 + 1 ] );
				DIF[ offsetDIF + ( ks * strideDIF ) ] = dlapy2( aa, bb );
			} else {
				// Caller-provided WORK holds (contiguous, LD=N): copy(A) at
				// [offsetWork .. +N*N) and copy(B) at [+N*N .. +2*N*N).
				// ztgsyl gets WORK from +2*N*N but, with ijob = IDIFJB = 3,
				// never touches it (the reference passes a length-1 DUMMY).
				n1 = 1;
				n2 = N - n1;

				// Copy A, B into WORK (contiguous, LD=N):
				zlacpy( 'all', N, N, A, strideA1, strideA2, offsetA, WORK, 1, N, offsetWork );
				zlacpy( 'all', N, N, B, strideB1, strideB2, offsetB, WORK, 1, N, offsetWork + ( N * N ) );

				// Move eigenvalue at k → position 0:
				ifst = k;
				ilst = 0;
				ilstOut[ 0 ] = ilst;
				res = ztgexc( false, false, N, WORK, 1, N, offsetWork, WORK, 1, N, offsetWork + ( N * N ), dummyQ, 1, 1, 0, dummyZ, 1, 1, 0, ifst, ilstOut );
				ierr = res;

				if ( ierr > 0 ) {
					DIF[ offsetDIF + ( ks * strideDIF ) ] = ZERO;
				} else {
					// Call ztgsyl with the submatrix offsets derived from the WORK layout (A-copy at [offsetWork..], B-copy at [offsetWork+N*N..], both LD=N).  With n1=1, n2=N-1 the six array arguments map to offsets (N*n1+n1), 0, n1, (N*n1+n1)+N*N, N*N, n1+N*N (each shifted by offsetWork):
					ztgsyl( 'no-transpose', IDIFJB, n2, n1, WORK, 1, N, offsetWork + ( N * n1 ) + n1, WORK, 1, N, offsetWork, WORK, 1, N, offsetWork + n1, WORK, 1, N, offsetWork + ( N * n1 ) + n1 + ( N * N ), WORK, 1, N, offsetWork + ( N * N ), WORK, 1, N, offsetWork + n1 + ( N * N ), scaleV, difV, WORK, 1, offsetWork + ( 2 * N * N ), IWORK, strideIWork, offsetIWork );
					DIF[ offsetDIF + ( ks * strideDIF ) ] = difV[ 0 ];
				}
			}
		}

		ks += 1;
	}

	return 0;
}


// EXPORTS //

export default ztgsna;
export { computeOptimalWorkSize };
