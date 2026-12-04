/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlaqr0 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlaqr0( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlaqr0( '10' ); // $ExpectError
	dlaqr0( true ); // $ExpectError
	dlaqr0( false ); // $ExpectError
	dlaqr0( null ); // $ExpectError
	dlaqr0( undefined ); // $ExpectError
	dlaqr0( [] ); // $ExpectError
	dlaqr0( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlaqr0(); // $ExpectError
}
