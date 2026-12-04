/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlartgp = require( './index' );


// TESTS //

// The function returns a void...
{
	dlartgp( 2, 2, 2, 2, 2 ); // $ExpectType void
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlartgp(); // $ExpectError
}

// The strided method returns a void...
{
	dlartgp.strided( 2, 2, 2, 2, 2 ); // $ExpectType void
}

// The compiler throws an error if the strided method is provided an unsupported number of arguments...
{
	dlartgp.strided(); // $ExpectError
}
