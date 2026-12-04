/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlaqps = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlaqps( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlaqps( '10' ); // $ExpectError
	dlaqps( true ); // $ExpectError
	dlaqps( false ); // $ExpectError
	dlaqps( null ); // $ExpectError
	dlaqps( undefined ); // $ExpectError
	dlaqps( [] ); // $ExpectError
	dlaqps( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlaqps(); // $ExpectError
}
