/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgesvd = require( './index' );


// TESTS //

// The function returns a number...
{
	const A = new Float64Array( 9 );
	const s = new Float64Array( 3 );
	const U = new Float64Array( 9 );
	const VT = new Float64Array( 9 );
	dgesvd( 'row-major', 'all-columns', 'all-rows', 3, 3, A, 3, s, 1, U, 3, VT, 3 ); // $ExpectType number
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dgesvd(); // $ExpectError
	dgesvd( 'row-major' ); // $ExpectError
}

// Attached to the main export is an `strided` method which returns a number...
{
	const A = new Float64Array( 9 );
	const s = new Float64Array( 3 );
	const U = new Float64Array( 9 );
	const VT = new Float64Array( 9 );
	dgesvd.strided( 'all-columns', 'all-rows', 3, 3, A, 1, 3, 0, s, 1, 0, U, 1, 3, 0, VT, 1, 3, 0 ); // $ExpectType number
}
