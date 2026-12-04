/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlartgs = require( './index' );


// TESTS //

// The function returns a void...
{
	dlartgs( 2, 2, 2, 2, 2 ); // $ExpectType void
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlartgs(); // $ExpectError
}

// The strided method returns a void...
{
	dlartgs.strided( 2, 2, 2, 2, 2 ); // $ExpectType void
}

// The compiler throws an error if the strided method is provided an unsupported number of arguments...
{
	dlartgs.strided(); // $ExpectError
}
