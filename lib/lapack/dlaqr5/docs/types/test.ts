/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlaqr5 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlaqr5( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlaqr5( '10' ); // $ExpectError
	dlaqr5( true ); // $ExpectError
	dlaqr5( false ); // $ExpectError
	dlaqr5( null ); // $ExpectError
	dlaqr5( undefined ); // $ExpectError
	dlaqr5( [] ); // $ExpectError
	dlaqr5( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlaqr5(); // $ExpectError
}
