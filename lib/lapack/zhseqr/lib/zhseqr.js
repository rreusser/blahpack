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

import { isLayout, stride2offset, format } from '../../../util.js';
import strided from './strided.js';
import workspace from './workspace.js';


// MAIN //

/**
* Computes the eigenvalues of a Hessenberg matrix H and, optionally, the matrices T and Z from the Schur decomposition H = Z T Zᴴ.
*
* @param {Layout} order - storage layout ('row-major' or 'column-major')
* @param {('eigenvalues'|'schur')} job - `'eigenvalues'`: compute eigenvalues only; `'schur'`: compute eigenvalues and the Schur form T.
* @param {('none'|'initialize'|'update')} compz - `'none'`: no Schur vectors are computed; `'initialize'`: Z is initialized to the unit matrix and the matrix Z of Schur vectors of H is returned; `'update'`: Z must contain an unitary matrix Q on entry, and the product Q*Z is returned.
* @param {NonNegativeInteger} N - the order of the matrix H.
* @param {integer} ilo - it is assumed that H is already upper triangular in rows and columns 0:ilo-1 and ihi+1:N-1 (0-based).
* @param {integer} ihi - it is assumed that H is already upper triangular in rows and columns 0:ilo-1 and ihi+1:N-1 (0-based).
* @param {Complex128Array} H - on entry, the upper Hessenberg matrix H. On exit, if INFO = 0 and `job === 'schur'`, H contains the upper triangular matrix T from the Schur decomposition (the Schur form).
* @param {PositiveInteger} LDH - leading dimension of `H`
* @param {Complex128Array} w - the computed eigenvalues.
* @param {integer} strideW - stride length for `w`
* @param {Complex128Array} Z - if `compz === 'none'`, Z is not referenced.
* @param {PositiveInteger} LDZ - leading dimension of `Z`
* @param {(Complex128Array|null)} WORK - workspace of at least `max(1,N)` complex elements (the reference's minimum), or `null` to allocate the reference's optimum (`max( max(1,N), LWKOPT of ZLAQR0 )`)
* @throws {TypeError} first argument must be a valid order
* @throws {TypeError} second argument must be one of the following: "eigenvalues", "schur"
* @throws {TypeError} third argument must be one of the following: "initialize", "none", "update"
* @throws {RangeError} fourth argument must be a nonnegative integer
* @throws {RangeError} fifth argument is invalid (rejected when `( ilo + 1 ) < 1 || ( ilo + 1 ) > max( 1, N )`)
* @throws {RangeError} sixth argument is invalid (rejected when `( ihi + 1 ) < min( ( ilo + 1 ), N ) || ( ihi + 1 ) > N`)
* @throws {RangeError} eighth argument must be greater than or equal to `max( 1, N )`
* @throws {RangeError} twelfth argument is invalid (rejected when `LDZ < 1 || ( ( compz === "initialize" || compz === "update" ) && LDZ < max( 1, N ) )`)
* @throws {TypeError} if a string argument is not a valid option
* @returns {integer} info status code
*/
function zhseqr( order, job, compz, N, ilo, ihi, H, LDH, w, strideW, Z, LDZ, WORK ) { // eslint-disable-line max-len, max-params

	if ( !isLayout( order ) ) {
		throw new TypeError( format( 'invalid argument. First argument must be a valid order. Value: `%s`.', order ) );
	}
	if ( job !== 'eigenvalues' && job !== 'schur' ) {
		throw new TypeError( format( 'invalid argument. Second argument must be one of the following: "eigenvalues", "schur". Value: `%s`.', job ) );
	}
	if ( compz !== 'initialize' && compz !== 'none' && compz !== 'update' ) {
		throw new TypeError( format( 'invalid argument. Third argument must be one of the following: "initialize", "none", "update". Value: `%s`.', compz ) );
	}
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. Fourth argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	if ( ( ilo + 1 ) < 1 || ( ilo + 1 ) > Math.max( 1, N ) ) {
		throw new RangeError( format( 'invalid argument. Fifth argument is invalid (rejected when `( ilo + 1 ) < 1 || ( ilo + 1 ) > max( 1, N )`). Value: `%d`.', ilo ) );
	}
	if ( ( ihi + 1 ) < Math.min( ( ilo + 1 ), N ) || ( ihi + 1 ) > N ) {
		throw new RangeError( format( 'invalid argument. Sixth argument is invalid (rejected when `( ihi + 1 ) < min( ( ilo + 1 ), N ) || ( ihi + 1 ) > N`). Value: `%d`.', ihi ) );
	}
	if ( LDH < Math.max( 1, N ) ) {
		throw new RangeError( format( 'invalid argument. Eighth argument must be greater than or equal to max(1,%d). Value: `%d`.', N, LDH ) );
	}
	if ( LDZ < 1 || ( ( compz === 'initialize' || compz === 'update' ) && LDZ < Math.max( 1, N ) ) ) {
		throw new RangeError( format( 'invalid argument. Twelfth argument is invalid (rejected when `LDZ < 1 || ( ( compz === "initialize" || compz === "update" ) && LDZ < max( 1, N ) )`). Value: `%d`.', LDZ ) );
	}
	const sh1 = ( order === 'column-major' ) ? 1 : LDH;
	const sh2 = ( order === 'column-major' ) ? LDH : 1;
	const sz1 = ( order === 'column-major' ) ? 1 : LDZ;
	const sz2 = ( order === 'column-major' ) ? LDZ : 1;
	const ow = stride2offset( N, strideW );
	( { WORK } = workspace( N, ilo, ihi, WORK ) );
	return strided( job, compz, N, ilo, ihi, H, sh1, sh2, 0, w, strideW, ow, Z, sz1, sz2, 0, WORK, 1, 0 ); // eslint-disable-line max-len
}


// EXPORTS //

export default zhseqr;
