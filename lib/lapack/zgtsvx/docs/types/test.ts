/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zgtsvx = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zgtsvx( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	zgtsvx( 10 ); // $ExpectError
	zgtsvx( true ); // $ExpectError
	zgtsvx( false ); // $ExpectError
	zgtsvx( null ); // $ExpectError
	zgtsvx( undefined ); // $ExpectError
	zgtsvx( [] ); // $ExpectError
	zgtsvx( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zgtsvx(); // $ExpectError
}
