/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import ddot = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	ddot( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	ddot( '10' ); // $ExpectError
	ddot( true ); // $ExpectError
	ddot( false ); // $ExpectError
	ddot( null ); // $ExpectError
	ddot( undefined ); // $ExpectError
	ddot( [] ); // $ExpectError
	ddot( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	ddot(); // $ExpectError
}
