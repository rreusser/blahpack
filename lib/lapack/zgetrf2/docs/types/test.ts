/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zgetrf2 = require( './index' );


// TESTS //

// The function returns a number...
{
	zgetrf2( 0 ); // $ExpectType number
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zgetrf2(); // $ExpectError
}
