/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dsygs2 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dsygs2( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dsygs2( '10' ); // $ExpectError
	dsygs2( true ); // $ExpectError
	dsygs2( false ); // $ExpectError
	dsygs2( null ); // $ExpectError
	dsygs2( undefined ); // $ExpectError
	dsygs2( [] ); // $ExpectError
	dsygs2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dsygs2(); // $ExpectError
}
