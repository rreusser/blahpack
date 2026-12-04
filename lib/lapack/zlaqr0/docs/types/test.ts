/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zlaqr0 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zlaqr0( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zlaqr0( '10' ); // $ExpectError
	zlaqr0( true ); // $ExpectError
	zlaqr0( false ); // $ExpectError
	zlaqr0( null ); // $ExpectError
	zlaqr0( undefined ); // $ExpectError
	zlaqr0( [] ); // $ExpectError
	zlaqr0( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlaqr0(); // $ExpectError
}
