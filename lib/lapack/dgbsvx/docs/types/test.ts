/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgbsvx = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dgbsvx( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dgbsvx( 10 ); // $ExpectError
	dgbsvx( true ); // $ExpectError
	dgbsvx( false ); // $ExpectError
	dgbsvx( null ); // $ExpectError
	dgbsvx( undefined ); // $ExpectError
	dgbsvx( [] ); // $ExpectError
	dgbsvx( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dgbsvx(); // $ExpectError
}
