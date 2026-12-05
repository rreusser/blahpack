/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import ztrexc = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	ztrexc( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	ztrexc( 10 ); // $ExpectError
	ztrexc( true ); // $ExpectError
	ztrexc( false ); // $ExpectError
	ztrexc( null ); // $ExpectError
	ztrexc( undefined ); // $ExpectError
	ztrexc( [] ); // $ExpectError
	ztrexc( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	ztrexc(); // $ExpectError
}
