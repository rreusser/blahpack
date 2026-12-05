/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zlar1v = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zlar1v( 2, 2, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, 2, 2, new Float64Array( 4 ), 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, new Float64Array( 4 ), 2 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlar1v(); // $ExpectError
}

// The strided method returns a Float64Array...
{
	zlar1v.strided( 2, 2, 2, 2, new Float64Array( 4 ), 2, 2, new Float64Array( 4 ), 2, 2, new Float64Array( 4 ), 2, 2, new Float64Array( 4 ), 2, 2, 2, 2, new Float64Array( 4 ), 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, new Float64Array( 4 ), 2, 2 ); // $ExpectType Float64Array
}

// The compiler throws an error if the strided method is provided an unsupported number of arguments...
{
	zlar1v.strided(); // $ExpectError
}
