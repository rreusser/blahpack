/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zlacrt = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zlacrt( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zlacrt( '10' ); // $ExpectError
	zlacrt( true ); // $ExpectError
	zlacrt( false ); // $ExpectError
	zlacrt( null ); // $ExpectError
	zlacrt( undefined ); // $ExpectError
	zlacrt( [] ); // $ExpectError
	zlacrt( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlacrt(); // $ExpectError
}
