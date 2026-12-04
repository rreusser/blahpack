/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import bench from '@stdlib/bench/lib/index.js';
import pkgJson from './../package.json' with { type: 'json' };
import dlamch from './../lib/dlamch.js';


// VARIABLES //

const pkg = pkgJson.name;
/** @type {Array<MachineParameter>} */
const CODES = [ 'epsilon', 'safe-minimum', 'base', 'precision', 'overflow' ];


// FUNCTIONS //

/**
* Benchmark function.
*
* @private
* @param {Benchmark} b - benchmark instance
*/
function benchmark( b ) {
	let y, i;

	b.tic();
	for ( i = 0; i < b.iterations; i++ ) {
		y = dlamch( CODES[ i % CODES.length ] );
		if ( Number.isNaN( y ) ) {
			b.fail( 'should not return NaN' );
		}
	}
	b.toc();
	if ( Number.isNaN( y ) ) {
		b.fail( 'should not return NaN' );
	}
	b.pass( 'benchmark finished' );
	b.end();
}


// MAIN //

bench( pkg, benchmark );
