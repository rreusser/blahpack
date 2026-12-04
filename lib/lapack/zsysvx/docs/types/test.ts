/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zsysvx = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zsysvx( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	zsysvx( 10 ); // $ExpectError
	zsysvx( true ); // $ExpectError
	zsysvx( false ); // $ExpectError
	zsysvx( null ); // $ExpectError
	zsysvx( undefined ); // $ExpectError
	zsysvx( [] ); // $ExpectError
	zsysvx( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zsysvx(); // $ExpectError
}
