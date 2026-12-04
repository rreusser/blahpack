/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zlaswp = require( './index' );


// TESTS //

// The function returns a any...
{
	zlaswp( 0 ); // $ExpectType any
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlaswp(); // $ExpectError
}
