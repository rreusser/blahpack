/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import ztrevc3 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	ztrevc3( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	ztrevc3( '10' ); // $ExpectError
	ztrevc3( true ); // $ExpectError
	ztrevc3( false ); // $ExpectError
	ztrevc3( null ); // $ExpectError
	ztrevc3( undefined ); // $ExpectError
	ztrevc3( [] ); // $ExpectError
	ztrevc3( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	ztrevc3(); // $ExpectError
}
