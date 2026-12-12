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
import uniform from '@stdlib/random/array/uniform/lib/index.js';
import pow from '@stdlib/math/base/special/pow/lib/index.js';
import { format } from '../../../util.js';
import pkgJson from './../package.json' with { type: 'json' };
import dlasq4 from './../lib/strided.js';


// VARIABLES //

const pkg = pkgJson.name;
/** @type {{ dtype: 'float64' }} */
const options = {
	'dtype': 'float64'
};


// FUNCTIONS //

/**
* Creates a benchmark function.
*
* @private
* @param {PositiveInteger} len - array length
* @returns {Function} benchmark function
*/
function createBenchmark( len ) {
	let k;

	// Positive qd array (ping-pong layout, pp = 0) of a problem of order `len`:
	const N = len;
	const q = uniform( N, 1.0, 2.0, options );
	const e = uniform( N, 0.01, 0.1, options );
	const z = new Float64Array( 4 * N );
	for ( k = 0; k < N; k++ ) {
		z[ 4 * k ] = q[ k ] + ( N - k );
		z[ ( 4 * k ) + 1 ] = z[ 4 * k ];
		z[ ( 4 * k ) + 2 ] = ( k < N - 1 ) ? e[ k ] : 0.0;
		z[ ( 4 * k ) + 3 ] = z[ ( 4 * k ) + 2 ];
	}
	const dn = z[ 4 * ( N - 1 ) ];
	const dn1 = z[ 4 * ( N - 2 ) ];
	const dn2 = z[ 4 * ( N - 3 ) ];
	return benchmark;

	/**
	* Benchmark function.
	*
	* @private
	* @param {Benchmark} b - benchmark instance
	*/
	function benchmark( b ) {
		const tau = new Float64Array( 1 );
		const ttype = new Int32Array( 1 );
		const g = new Float64Array( 1 );
		let y, i;

		b.tic();
		for ( i = 0; i < b.iterations; i++ ) {
			tau[ 0 ] = 0.0;
			ttype[ 0 ] = 0;
			g[ 0 ] = 0.0;
			dlasq4( 0, N - 1, z, 1, 0, 0, N - 1, dn, dn1, dn2, dn, dn1, dn2, tau, ttype, g );
			y = {
				'tau': tau[ 0 ],
				'ttype': ttype[ 0 ],
				'g': g[ 0 ]
			};
			if ( Number.isNaN( y.tau ) ) {
				b.fail( 'should not return NaN' );
			}
		}
		b.toc();
		if ( Number.isNaN( y.tau ) ) {
			b.fail( 'should not return NaN' );
		}
		b.pass( 'benchmark finished' );
		b.end();
	}
}


// MAIN //

/**
* Main execution sequence.
*
* @private
*/
function main() {
	let len, f, i;

	const min = 1; // 10^min
	const max = 6; // 10^max

	for ( i = min; i <= max; i++ ) {
		len = pow( 10, i );
		f = createBenchmark( len );
		bench( format( '%s:strided:len=%d', pkg, len ), f );
	}
}

main();
