/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgees = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dgees( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dgees( 10 ); // $ExpectError
	dgees( true ); // $ExpectError
	dgees( false ); // $ExpectError
	dgees( null ); // $ExpectError
	dgees( undefined ); // $ExpectError
	dgees( [] ); // $ExpectError
	dgees( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dgees(); // $ExpectError
}
