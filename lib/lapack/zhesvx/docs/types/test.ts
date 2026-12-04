/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zhesvx = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zhesvx( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	zhesvx( 10 ); // $ExpectError
	zhesvx( true ); // $ExpectError
	zhesvx( false ); // $ExpectError
	zhesvx( null ); // $ExpectError
	zhesvx( undefined ); // $ExpectError
	zhesvx( [] ); // $ExpectError
	zhesvx( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zhesvx(); // $ExpectError
}
