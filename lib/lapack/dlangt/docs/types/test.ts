/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlangt = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlangt( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dlangt( 10 ); // $ExpectError
	dlangt( true ); // $ExpectError
	dlangt( false ); // $ExpectError
	dlangt( null ); // $ExpectError
	dlangt( undefined ); // $ExpectError
	dlangt( [] ); // $ExpectError
	dlangt( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlangt(); // $ExpectError
}
