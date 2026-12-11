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

import { isLayout, stride2offset, format } from '../../../util.js';
import strided from './strided.js';
import workspace from './workspace.js';


// MAIN //

/**
* Reduce a general matrix to upper Hessenberg form (unblocked).
*
* @param {Layout} order - storage layout ('row-major' or 'column-major')
* @param {NonNegativeInteger} N - number of columns
* @param {integer} ilo - it is assumed that A is already upper triangular in rows and columns 0:ilo-1 and ihi+1:N-1 (0-based).
* @param {integer} ihi - it is assumed that A is already upper triangular in rows and columns 0:ilo-1 and ihi+1:N-1 (0-based).
* @param {Float64Array} A - input matrix
* @param {PositiveInteger} LDA - leading dimension of `A`
* @param {Float64Array} TAU - input array
* @param {integer} strideTAU - `TAU` stride length
* @param {(Float64Array|null)} WORK - input array
* @throws {TypeError} first argument must be a valid order
* @throws {RangeError} second argument must be a nonnegative integer
* @throws {RangeError} third argument is invalid (rejected when `( ilo + 1 ) < 1 || ( ilo + 1 ) > max( 1, N )`)
* @throws {RangeError} fourth argument is invalid (rejected when `( ihi + 1 ) < min( ( ilo + 1 ), N ) || ( ihi + 1 ) > N`)
* @throws {RangeError} sixth argument must be greater than or equal to `max( 1, N )`
* @returns {integer} info status code
*/
function dgehd2( order, N, ilo, ihi, A, LDA, TAU, strideTAU, WORK ) {
	let sa1, sa2;

	if ( !isLayout( order ) ) {
		throw new TypeError( format( 'invalid argument. First argument must be a valid order. Value: `%s`.', order ) );
	}
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. Second argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	if ( ( ilo + 1 ) < 1 || ( ilo + 1 ) > Math.max( 1, N ) ) {
		throw new RangeError( format( 'invalid argument. Third argument is invalid (rejected when `( ilo + 1 ) < 1 || ( ilo + 1 ) > max( 1, N )`). Value: `%d`.', ilo ) );
	}
	if ( ( ihi + 1 ) < Math.min( ( ilo + 1 ), N ) || ( ihi + 1 ) > N ) {
		throw new RangeError( format( 'invalid argument. Fourth argument is invalid (rejected when `( ihi + 1 ) < min( ( ilo + 1 ), N ) || ( ihi + 1 ) > N`). Value: `%d`.', ihi ) );
	}
	if ( LDA < Math.max( 1, N ) ) {
		throw new RangeError( format( 'invalid argument. Sixth argument must be greater than or equal to max(1,%d). Value: `%d`.', N, LDA ) );
	}
	if ( order === 'column-major' ) {
		sa1 = 1;
		sa2 = LDA;
	} else {
		sa1 = LDA;
		sa2 = 1;
	}
	const ot = stride2offset( N - 1, strideTAU );
	( { WORK } = workspace( N, WORK ) );
	return strided( N, ilo, ihi, A, sa1, sa2, 0, TAU, strideTAU, ot, WORK, 1, 0 );
}


// EXPORTS //

export default dgehd2;
