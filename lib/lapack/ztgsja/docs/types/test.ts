/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import ztgsja = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	ztgsja( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	ztgsja( 10 ); // $ExpectError
	ztgsja( true ); // $ExpectError
	ztgsja( false ); // $ExpectError
	ztgsja( null ); // $ExpectError
	ztgsja( undefined ); // $ExpectError
	ztgsja( [] ); // $ExpectError
	ztgsja( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	ztgsja(); // $ExpectError
}
