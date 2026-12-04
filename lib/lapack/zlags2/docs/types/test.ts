/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zlags2 = require( './index' );


// TESTS //

// The function returns a void...
{
	zlags2( true ); // $ExpectType void
}

// The compiler throws an error if the function is provided a first argument which is not a boolean...
{
	zlags2( '10' ); // $ExpectError
	zlags2( 10 ); // $ExpectError
	zlags2( null ); // $ExpectError
	zlags2( undefined ); // $ExpectError
	zlags2( [] ); // $ExpectError
	zlags2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlags2(); // $ExpectError
}
