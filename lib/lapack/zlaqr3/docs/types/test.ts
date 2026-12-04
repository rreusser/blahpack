/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zlaqr3 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zlaqr3( new Float64Array( 25 ) ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a Float64Array...
{
	zlaqr3( '10' ); // $ExpectError
	zlaqr3( 10 ); // $ExpectError
	zlaqr3( true ); // $ExpectError
	zlaqr3( false ); // $ExpectError
	zlaqr3( null ); // $ExpectError
	zlaqr3( undefined ); // $ExpectError
	zlaqr3( [] ); // $ExpectError
	zlaqr3( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlaqr3(); // $ExpectError
}
