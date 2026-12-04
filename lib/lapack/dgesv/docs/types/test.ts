/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgesv = require( './index' );


// TESTS //

// The function returns a number...
{
	const A = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	const IPIV = new Int32Array( 2 );
	const B = new Float64Array( [ 1.0, 2.0 ] );

	dgesv( 'row-major', 2, 1, A, 2, IPIV, 1, B, 2 ); // $ExpectType number
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dgesv(); // $ExpectError
	dgesv( 'row-major' ); // $ExpectError
}

// The strided method returns a number...
{
	const A = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	const IPIV = new Int32Array( 2 );
	const B = new Float64Array( [ 1.0, 2.0 ] );

	dgesv.strided( 2, 1, A, 1, 2, 0, IPIV, 1, 0, B, 1, 2, 0 ); // $ExpectType number
}

// The compiler throws an error if the strided method is provided an unsupported number of arguments...
{
	dgesv.strided(); // $ExpectError
	dgesv.strided( 2 ); // $ExpectError
}
