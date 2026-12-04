/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zgetc2 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zgetc2( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zgetc2( '10' ); // $ExpectError
	zgetc2( true ); // $ExpectError
	zgetc2( false ); // $ExpectError
	zgetc2( null ); // $ExpectError
	zgetc2( undefined ); // $ExpectError
	zgetc2( [] ); // $ExpectError
	zgetc2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zgetc2(); // $ExpectError
}
