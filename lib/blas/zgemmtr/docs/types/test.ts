/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128Array = require( '@stdlib/array/complex128' );
import Complex128 = require( '@stdlib/complex/float64/ctor' );
import zgemmtr from './index';


// TESTS //

// The function returns a Complex128Array...
{
	const z = new Complex128( 1.0, 0.0 );
	zgemmtr( 'column-major', 'upper', 'no-transpose', 'no-transpose', 2, 2, z, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, z, new Complex128Array( 4 ), 2 ); // $ExpectType Complex128Array
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zgemmtr(); // $ExpectError
}

// The strided method returns a Complex128Array...
{
	const z = new Complex128( 1.0, 0.0 );
	zgemmtr.strided( 'upper', 'no-transpose', 'no-transpose', 2, 2, z, new Complex128Array( 4 ), 1, 2, 0, new Complex128Array( 4 ), 1, 2, 0, z, new Complex128Array( 4 ), 1, 2, 0 ); // $ExpectType Complex128Array
}

// The compiler throws an error if the strided method is provided an unsupported number of arguments...
{
	zgemmtr.strided(); // $ExpectError
}
