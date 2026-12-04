/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zdrot = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zdrot( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zdrot( '10' ); // $ExpectError
	zdrot( true ); // $ExpectError
	zdrot( false ); // $ExpectError
	zdrot( null ); // $ExpectError
	zdrot( undefined ); // $ExpectError
	zdrot( [] ); // $ExpectError
	zdrot( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zdrot(); // $ExpectError
}
