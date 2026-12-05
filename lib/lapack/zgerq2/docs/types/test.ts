/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zgerq2 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zgerq2( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zgerq2( '10' ); // $ExpectError
	zgerq2( true ); // $ExpectError
	zgerq2( false ); // $ExpectError
	zgerq2( null ); // $ExpectError
	zgerq2( undefined ); // $ExpectError
	zgerq2( [] ); // $ExpectError
	zgerq2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zgerq2(); // $ExpectError
}
