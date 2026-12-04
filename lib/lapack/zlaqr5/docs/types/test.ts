/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zlaqr5 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zlaqr5( new Float64Array( 25 ) ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a Float64Array...
{
	zlaqr5( '10' ); // $ExpectError
	zlaqr5( 10 ); // $ExpectError
	zlaqr5( true ); // $ExpectError
	zlaqr5( false ); // $ExpectError
	zlaqr5( null ); // $ExpectError
	zlaqr5( undefined ); // $ExpectError
	zlaqr5( [] ); // $ExpectError
	zlaqr5( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlaqr5(); // $ExpectError
}
