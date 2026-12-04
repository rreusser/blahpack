/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zheevx = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zheevx( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	zheevx( 10 ); // $ExpectError
	zheevx( true ); // $ExpectError
	zheevx( false ); // $ExpectError
	zheevx( null ); // $ExpectError
	zheevx( undefined ); // $ExpectError
	zheevx( [] ); // $ExpectError
	zheevx( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zheevx(); // $ExpectError
}
