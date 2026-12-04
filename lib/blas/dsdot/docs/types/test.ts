/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dsdot = require( './index' );


// TESTS //

// The function returns a Float32Array...
{
	dsdot( 10 ); // $ExpectType Float32Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dsdot( '10' ); // $ExpectError
	dsdot( true ); // $ExpectError
	dsdot( false ); // $ExpectError
	dsdot( null ); // $ExpectError
	dsdot( undefined ); // $ExpectError
	dsdot( [] ); // $ExpectError
	dsdot( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dsdot(); // $ExpectError
}
