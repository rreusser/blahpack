/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dasum = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dasum( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dasum( '10' ); // $ExpectError
	dasum( true ); // $ExpectError
	dasum( false ); // $ExpectError
	dasum( null ); // $ExpectError
	dasum( undefined ); // $ExpectError
	dasum( [] ); // $ExpectError
	dasum( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dasum(); // $ExpectError
}
