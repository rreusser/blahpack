/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zlacn2 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zlacn2( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zlacn2( '10' ); // $ExpectError
	zlacn2( true ); // $ExpectError
	zlacn2( false ); // $ExpectError
	zlacn2( null ); // $ExpectError
	zlacn2( undefined ); // $ExpectError
	zlacn2( [] ); // $ExpectError
	zlacn2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlacn2(); // $ExpectError
}
