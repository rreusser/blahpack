/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgesvx = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dgesvx( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dgesvx( 10 ); // $ExpectError
	dgesvx( true ); // $ExpectError
	dgesvx( false ); // $ExpectError
	dgesvx( null ); // $ExpectError
	dgesvx( undefined ); // $ExpectError
	dgesvx( [] ); // $ExpectError
	dgesvx( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dgesvx(); // $ExpectError
}
