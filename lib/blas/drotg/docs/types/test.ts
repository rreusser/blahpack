/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import drotg = require( './index' );


// TESTS //

// The function returns a void...
{
	drotg( new Float64Array( 25 ) ); // $ExpectType void
}

// The compiler throws an error if the function is provided a first argument which is not a Float64Array...
{
	drotg( '10' ); // $ExpectError
	drotg( 10 ); // $ExpectError
	drotg( true ); // $ExpectError
	drotg( false ); // $ExpectError
	drotg( null ); // $ExpectError
	drotg( undefined ); // $ExpectError
	drotg( [] ); // $ExpectError
	drotg( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	drotg(); // $ExpectError
}
