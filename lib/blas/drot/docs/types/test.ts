/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import drot = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	drot( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	drot( '10' ); // $ExpectError
	drot( true ); // $ExpectError
	drot( false ); // $ExpectError
	drot( null ); // $ExpectError
	drot( undefined ); // $ExpectError
	drot( [] ); // $ExpectError
	drot( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	drot(); // $ExpectError
}
