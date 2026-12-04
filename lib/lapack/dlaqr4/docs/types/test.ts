/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlaqr4 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlaqr4( true ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a boolean...
{
	dlaqr4( '10' ); // $ExpectError
	dlaqr4( 10 ); // $ExpectError
	dlaqr4( null ); // $ExpectError
	dlaqr4( undefined ); // $ExpectError
	dlaqr4( [] ); // $ExpectError
	dlaqr4( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlaqr4(); // $ExpectError
}
