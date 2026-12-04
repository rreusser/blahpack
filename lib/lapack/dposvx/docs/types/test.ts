/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dposvx = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dposvx( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dposvx( 10 ); // $ExpectError
	dposvx( true ); // $ExpectError
	dposvx( false ); // $ExpectError
	dposvx( null ); // $ExpectError
	dposvx( undefined ); // $ExpectError
	dposvx( [] ); // $ExpectError
	dposvx( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dposvx(); // $ExpectError
}
