/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dtgsja = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dtgsja( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dtgsja( 10 ); // $ExpectError
	dtgsja( true ); // $ExpectError
	dtgsja( false ); // $ExpectError
	dtgsja( null ); // $ExpectError
	dtgsja( undefined ); // $ExpectError
	dtgsja( [] ); // $ExpectError
	dtgsja( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dtgsja(); // $ExpectError
}
