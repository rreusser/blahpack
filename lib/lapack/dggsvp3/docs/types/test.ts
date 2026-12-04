/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dggsvp3 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dggsvp3( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dggsvp3( 10 ); // $ExpectError
	dggsvp3( true ); // $ExpectError
	dggsvp3( false ); // $ExpectError
	dggsvp3( null ); // $ExpectError
	dggsvp3( undefined ); // $ExpectError
	dggsvp3( [] ); // $ExpectError
	dggsvp3( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dggsvp3(); // $ExpectError
}
