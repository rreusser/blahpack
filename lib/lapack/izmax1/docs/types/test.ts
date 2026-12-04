/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import izmax1 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	izmax1( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	izmax1( '10' ); // $ExpectError
	izmax1( true ); // $ExpectError
	izmax1( false ); // $ExpectError
	izmax1( null ); // $ExpectError
	izmax1( undefined ); // $ExpectError
	izmax1( [] ); // $ExpectError
	izmax1( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	izmax1(); // $ExpectError
}
