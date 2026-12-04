/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dzasum = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dzasum( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dzasum( '10' ); // $ExpectError
	dzasum( true ); // $ExpectError
	dzasum( false ); // $ExpectError
	dzasum( null ); // $ExpectError
	dzasum( undefined ); // $ExpectError
	dzasum( [] ); // $ExpectError
	dzasum( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dzasum(); // $ExpectError
}
