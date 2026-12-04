/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zgbsvx = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zgbsvx( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	zgbsvx( 10 ); // $ExpectError
	zgbsvx( true ); // $ExpectError
	zgbsvx( false ); // $ExpectError
	zgbsvx( null ); // $ExpectError
	zgbsvx( undefined ); // $ExpectError
	zgbsvx( [] ); // $ExpectError
	zgbsvx( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zgbsvx(); // $ExpectError
}
