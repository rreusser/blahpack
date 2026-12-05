/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zla_wwaddw = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zla_wwaddw( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zla_wwaddw( '10' ); // $ExpectError
	zla_wwaddw( true ); // $ExpectError
	zla_wwaddw( false ); // $ExpectError
	zla_wwaddw( null ); // $ExpectError
	zla_wwaddw( undefined ); // $ExpectError
	zla_wwaddw( [] ); // $ExpectError
	zla_wwaddw( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zla_wwaddw(); // $ExpectError
}
