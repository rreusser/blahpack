/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dpbtf2 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dpbtf2( 0 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dpbtf2(); // $ExpectError
}
