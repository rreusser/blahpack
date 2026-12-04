/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlarmm = require( './index' );


// TESTS //

// The function returns a number...
{
	dlarmm( 2, 2, 2 ); // $ExpectType number
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlarmm(); // $ExpectError
}

// The strided method returns a number...
{
	dlarmm.strided( 2, 2, 2 ); // $ExpectType number
}

// The compiler throws an error if the strided method is provided an unsupported number of arguments...
{
	dlarmm.strided(); // $ExpectError
}
