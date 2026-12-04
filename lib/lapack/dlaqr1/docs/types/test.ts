/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlaqr1 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlaqr1( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlaqr1( '10' ); // $ExpectError
	dlaqr1( true ); // $ExpectError
	dlaqr1( false ); // $ExpectError
	dlaqr1( null ); // $ExpectError
	dlaqr1( undefined ); // $ExpectError
	dlaqr1( [] ); // $ExpectError
	dlaqr1( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlaqr1(); // $ExpectError
}
