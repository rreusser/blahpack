/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zrotg = require( './index' );


// TESTS //

// The function returns a void...
{
	zrotg( 10 ); // $ExpectType void
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zrotg( '10' ); // $ExpectError
	zrotg( true ); // $ExpectError
	zrotg( false ); // $ExpectError
	zrotg( null ); // $ExpectError
	zrotg( undefined ); // $ExpectError
	zrotg( [] ); // $ExpectError
	zrotg( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zrotg(); // $ExpectError
}
