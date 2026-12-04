/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dtrsen = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dtrsen( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dtrsen( 10 ); // $ExpectError
	dtrsen( true ); // $ExpectError
	dtrsen( false ); // $ExpectError
	dtrsen( null ); // $ExpectError
	dtrsen( undefined ); // $ExpectError
	dtrsen( [] ); // $ExpectError
	dtrsen( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dtrsen(); // $ExpectError
}
