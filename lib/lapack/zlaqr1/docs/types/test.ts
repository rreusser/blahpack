/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zlaqr1 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zlaqr1( new Float64Array( 25 ) ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a Float64Array...
{
	zlaqr1( '10' ); // $ExpectError
	zlaqr1( 10 ); // $ExpectError
	zlaqr1( true ); // $ExpectError
	zlaqr1( false ); // $ExpectError
	zlaqr1( null ); // $ExpectError
	zlaqr1( undefined ); // $ExpectError
	zlaqr1( [] ); // $ExpectError
	zlaqr1( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlaqr1(); // $ExpectError
}
