/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlacn2 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlacn2( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlacn2( '10' ); // $ExpectError
	dlacn2( true ); // $ExpectError
	dlacn2( false ); // $ExpectError
	dlacn2( null ); // $ExpectError
	dlacn2( undefined ); // $ExpectError
	dlacn2( [] ); // $ExpectError
	dlacn2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlacn2(); // $ExpectError
}
