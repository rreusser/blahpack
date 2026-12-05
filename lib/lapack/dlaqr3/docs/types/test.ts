/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlaqr3 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlaqr3( true ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a boolean...
{
	dlaqr3( '10' ); // $ExpectError
	dlaqr3( 10 ); // $ExpectError
	dlaqr3( null ); // $ExpectError
	dlaqr3( undefined ); // $ExpectError
	dlaqr3( [] ); // $ExpectError
	dlaqr3( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlaqr3(); // $ExpectError
}
