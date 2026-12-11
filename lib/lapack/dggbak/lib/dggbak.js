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

import { isLayout, stride2offset, format, isOperationSide } from '../../../util.js';
import base from './base.js';


// MAIN //

/**
* Forms the right or left eigenvectors of a real generalized eigenvalue problem by backward transformation on the computed eigenvectors of the balanced matrix output by DGGBAL.
*
* @param {Layout} order - storage layout (`'row-major'` or `'column-major'`)
* @param {('none'|'permute'|'scale'|'both')} job - specifies the type of backward transformation: `'none'`, `'permute'`, `'scale'`, or `'both'`
* @param {OperationSide} side - `'right'` for right eigenvectors, `'left'` for left eigenvectors
* @param {NonNegativeInteger} N - number of rows of `V`
* @param {integer} ilo - ilo from balancing (0-based)
* @param {integer} ihi - ihi from balancing (0-based)
* @param {Float64Array} LSCALE - left scaling/permutation factors from DGGBAL; its permutation entries (outside `ilo`..`ihi`) are 0-based row/column indices
* @param {integer} strideLSCALE - stride for `LSCALE`
* @param {Float64Array} RSCALE - right scaling/permutation factors from DGGBAL; its permutation entries (outside `ilo`..`ihi`) are 0-based row/column indices
* @param {integer} strideRSCALE - stride for `RSCALE`
* @param {NonNegativeInteger} M - number of columns of `V`
* @param {Float64Array} V - eigenvector matrix (modified in-place)
* @param {PositiveInteger} LDV - leading dimension of `V`
* @throws {TypeError} first argument must be a valid order
* @throws {TypeError} second argument must be one of the following: "both", "none", "permute", "scale"
* @throws {TypeError} third argument must be a valid operation side
* @throws {RangeError} fourth argument must be a nonnegative integer
* @throws {RangeError} fifth argument is invalid (rejected when `( ilo + 1 ) < 1`)
* @throws {RangeError} fifth argument is invalid (rejected when `N === 0 && ( ihi + 1 ) === 0 && ( ilo + 1 ) !== 1`)
* @throws {RangeError} sixth argument is invalid (rejected when `N > 0 && ( ( ihi + 1 ) < ( ilo + 1 ) || ( ihi + 1 ) > max( 1, N ) )`)
* @throws {RangeError} sixth argument is invalid (rejected when `N === 0 && ( ilo + 1 ) === 1 && ( ihi + 1 ) !== 0`)
* @throws {RangeError} eleventh argument must be a nonnegative integer
* @throws {RangeError} thirteenth argument must be greater than or equal to `max( 1, N )` (column-major)
* @throws {RangeError} thirteenth argument must be greater than or equal to `max( 1, M )` (row-major)
* @returns {integer} status code (0 = success)
*/
function dggbak( order, job, side, N, ilo, ihi, LSCALE, strideLSCALE, RSCALE, strideRSCALE, M, V, LDV ) {
	let sv1, sv2;

	if ( !isLayout( order ) ) {
		throw new TypeError( format( 'invalid argument. First argument must be a valid order. Value: `%s`.', order ) );
	}
	if ( job !== 'both' && job !== 'none' && job !== 'permute' && job !== 'scale' ) {
		throw new TypeError( format( 'invalid argument. Second argument must be one of the following: "both", "none", "permute", "scale". Value: `%s`.', job ) );
	}
	if ( !isOperationSide( side ) ) {
		throw new TypeError( format( 'invalid argument. Third argument must be a valid operation side. Value: `%s`.', side ) );
	}
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. Fourth argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	if ( ( ilo + 1 ) < 1 ) {
		throw new RangeError( format( 'invalid argument. Fifth argument is invalid (rejected when `( ilo + 1 ) < 1`). Value: `%d`.', ilo ) );
	}
	if ( N === 0 && ( ihi + 1 ) === 0 && ( ilo + 1 ) !== 1 ) {
		throw new RangeError( format( 'invalid argument. Fifth argument is invalid (rejected when `N === 0 && ( ihi + 1 ) === 0 && ( ilo + 1 ) !== 1`). Value: `%d`.', ilo ) );
	}
	if ( N > 0 && ( ( ihi + 1 ) < ( ilo + 1 ) || ( ihi + 1 ) > Math.max( 1, N ) ) ) {
		throw new RangeError( format( 'invalid argument. Sixth argument is invalid (rejected when `N > 0 && ( ( ihi + 1 ) < ( ilo + 1 ) || ( ihi + 1 ) > max( 1, N ) )`). Value: `%d`.', ihi ) );
	}
	if ( N === 0 && ( ilo + 1 ) === 1 && ( ihi + 1 ) !== 0 ) {
		throw new RangeError( format( 'invalid argument. Sixth argument is invalid (rejected when `N === 0 && ( ilo + 1 ) === 1 && ( ihi + 1 ) !== 0`). Value: `%d`.', ihi ) );
	}
	if ( M < 0 ) {
		throw new RangeError( format( 'invalid argument. Eleventh argument must be a nonnegative integer. Value: `%d`.', M ) );
	}
	if ( order === 'column-major' && ( LDV < Math.max( 1, N ) ) ) {
		throw new RangeError( format( 'invalid argument. Thirteenth argument must be greater than or equal to max(1,%d). Value: `%d`.', N, LDV ) );
	}
	if ( order === 'row-major' && ( LDV < Math.max( 1, M ) ) ) {
		throw new RangeError( format( 'invalid argument. Thirteenth argument must be greater than or equal to max(1,%d). Value: `%d`.', M, LDV ) );
	}
	if ( order === 'column-major' ) {
		sv1 = 1;
		sv2 = LDV;
	} else {
		sv1 = LDV;
		sv2 = 1;
	}
	const ol = stride2offset( N, strideLSCALE );
	const or = stride2offset( N, strideRSCALE );
	return base( job, side, N, ilo, ihi, LSCALE, strideLSCALE, ol, RSCALE, strideRSCALE, or, M, V, sv1, sv2, 0 );
}


// EXPORTS //

export default dggbak;
