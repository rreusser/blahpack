/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dptsvx = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dptsvx( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dptsvx( 10 ); // $ExpectError
	dptsvx( true ); // $ExpectError
	dptsvx( false ); // $ExpectError
	dptsvx( null ); // $ExpectError
	dptsvx( undefined ); // $ExpectError
	dptsvx( [] ); // $ExpectError
	dptsvx( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dptsvx(); // $ExpectError
}
