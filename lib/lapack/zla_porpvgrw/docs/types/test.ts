/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zla_porpvgrw = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zla_porpvgrw( 0 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zla_porpvgrw(); // $ExpectError
}
