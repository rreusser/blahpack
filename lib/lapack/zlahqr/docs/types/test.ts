/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zlahqr = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zlahqr( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zlahqr( '10' ); // $ExpectError
	zlahqr( true ); // $ExpectError
	zlahqr( false ); // $ExpectError
	zlahqr( null ); // $ExpectError
	zlahqr( undefined ); // $ExpectError
	zlahqr( [] ); // $ExpectError
	zlahqr( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlahqr(); // $ExpectError
}
