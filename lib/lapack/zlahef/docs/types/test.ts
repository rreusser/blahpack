/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zlahef = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zlahef( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zlahef( '10' ); // $ExpectError
	zlahef( true ); // $ExpectError
	zlahef( false ); // $ExpectError
	zlahef( null ); // $ExpectError
	zlahef( undefined ); // $ExpectError
	zlahef( [] ); // $ExpectError
	zlahef( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlahef(); // $ExpectError
}
