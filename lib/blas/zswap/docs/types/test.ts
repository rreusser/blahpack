/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zswap = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zswap( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zswap( '10' ); // $ExpectError
	zswap( true ); // $ExpectError
	zswap( false ); // $ExpectError
	zswap( null ); // $ExpectError
	zswap( undefined ); // $ExpectError
	zswap( [] ); // $ExpectError
	zswap( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zswap(); // $ExpectError
}
