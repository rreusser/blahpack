/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import dscal from '../../../blas/dscal/lib/base.js';
import dswap from '../../../blas/dswap/lib/base.js';


// MAIN //

/**
* Back-transforms eigenvectors after balancing by dgebal.
*
* Forms the right or left eigenvectors of a real general matrix by backward
* transformation on the computed eigenvectors of the balanced matrix output
* by dgebal.
*
* ## Notes
*
* -   ILO and IHI are 1-based (matching Fortran convention from dgebal output).
* -   JOB must be the same as the argument JOB supplied to dgebal.
*
* @private
* @param {('none'|'permute'|'scale'|'both')} job - `'none'`, `'permute'`, `'scale'`, or `'both'`
* @param {OperationSide} side - `'right'` for right eigenvectors, `'left'` for left eigenvectors
* @param {NonNegativeInteger} N - number of rows of the matrix V
* @param {integer} ilo - index determined by dgebal (0-based)
* @param {integer} ihi - index determined by dgebal (0-based)
* @param {Float64Array} SCALE - permutation and scaling factors from dgebal; its permutation entries (outside `ilo`..`ihi`) are 0-based row/column indices
* @param {integer} strideSCALE - stride length for `SCALE`
* @param {NonNegativeInteger} offsetSCALE - starting index for `SCALE`
* @param {NonNegativeInteger} M - number of columns of the matrix V
* @param {Float64Array} V - matrix of eigenvectors to be transformed (overwritten on exit)
* @param {integer} strideV1 - stride of the first dimension of `V`
* @param {integer} strideV2 - stride of the second dimension of `V`
* @param {NonNegativeInteger} offsetV - starting index for `V`
* @returns {integer} status code (0 = success)
*/
function dgebak( job, side, N, ilo, ihi, SCALE, strideSCALE, offsetSCALE, M, V, strideV1, strideV2, offsetV ) { // eslint-disable-line max-len, max-params
	let ii, s, i, k;

	const rightv = ( side === 'right' );
	const leftv = ( side === 'left' );

	// Quick return if possible:
	if ( N === 0 || M === 0 || job === 'none' ) {
		return 0;
	}

	// ILO and IHI are 0-based (CONVENTIONS S12):
	const ilo0 = ilo;
	const ihi0 = ihi;

	// Backward balance (scaling):
	if ( ilo0 !== ihi0 ) {
		if ( job === 'scale' || job === 'both' ) {
			if ( rightv ) {
				// For right eigenvectors, scale row i by SCALE(i):
				for ( i = ilo0; i <= ihi0; i++ ) {
					s = SCALE[ offsetSCALE + i * strideSCALE ];
					dscal( M, s, V, strideV2, offsetV + i * strideV1 );
				}
			}
			if ( leftv ) {
				// For left eigenvectors, scale row i by 1/SCALE(i):
				for ( i = ilo0; i <= ihi0; i++ ) {
					s = 1.0 / SCALE[ offsetSCALE + i * strideSCALE ];
					dscal( M, s, V, strideV2, offsetV + i * strideV1 );
				}
			}
		}
	}

	// Backward permutation:
	// For II = 1 to N (1-based), process rows outside [ILO, IHI]:
	//   - rows below ILO are visited in reverse: i = ILO - II
	//   - rows above IHI are visited in order: i = II
	if ( job === 'permute' || job === 'both' ) {
		if ( rightv ) {
			for ( ii = 0; ii < N; ii++ ) {
				i = ii;
				if ( i >= ilo0 && i <= ihi0 ) {
					continue;
				}
				if ( i < ilo0 ) {
					// Fortran: I = ILO - II (with 1-based II)
					// In 0-based: i = (ilo-1) - (ii+1) = ilo0 - ii - 1
					i = ilo0 - ii - 1;
				}
				k = SCALE[ offsetSCALE + i * strideSCALE ] | 0; // a 0-based permutation index (CONVENTIONS S12)

				if ( k === i ) {
					continue;
				}
				dswap( M, V, strideV2, offsetV + i * strideV1, V, strideV2, offsetV + k * strideV1 );
			}
		}
		if ( leftv ) {
			for ( ii = 0; ii < N; ii++ ) {
				i = ii;
				if ( i >= ilo0 && i <= ihi0 ) {
					continue;
				}
				if ( i < ilo0 ) {
					i = ilo0 - ii - 1;
				}
				k = SCALE[ offsetSCALE + i * strideSCALE ] | 0; // a 0-based permutation index (CONVENTIONS S12)
				if ( k === i ) {
					continue;
				}
				dswap( M, V, strideV2, offsetV + i * strideV1, V, strideV2, offsetV + k * strideV1 );
			}
		}
	}

	return 0;
}


// EXPORTS //

export default dgebak;
