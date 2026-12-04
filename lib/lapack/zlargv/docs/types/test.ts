/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zlargv = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zlargv( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zlargv( '10' ); // $ExpectError
	zlargv( true ); // $ExpectError
	zlargv( false ); // $ExpectError
	zlargv( null ); // $ExpectError
	zlargv( undefined ); // $ExpectError
	zlargv( [] ); // $ExpectError
	zlargv( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlargv(); // $ExpectError
}
