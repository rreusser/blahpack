/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import izamax = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	izamax( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	izamax( '10' ); // $ExpectError
	izamax( true ); // $ExpectError
	izamax( false ); // $ExpectError
	izamax( null ); // $ExpectError
	izamax( undefined ); // $ExpectError
	izamax( [] ); // $ExpectError
	izamax( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	izamax(); // $ExpectError
}
