/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zgesvx = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zgesvx( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	zgesvx( 10 ); // $ExpectError
	zgesvx( true ); // $ExpectError
	zgesvx( false ); // $ExpectError
	zgesvx( null ); // $ExpectError
	zgesvx( undefined ); // $ExpectError
	zgesvx( [] ); // $ExpectError
	zgesvx( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zgesvx(); // $ExpectError
}
