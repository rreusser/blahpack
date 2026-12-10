/**
* Tests of the rename-insensitive fingerprints of the mutant gates (ticket 0138, bin/lib/builtin-renames.mjs).
*/

import test from 'node:test';
import assert from 'node:assert/strict';
import { importRenames, canonicalTokens } from './builtin-renames.mjs';
import { sites, mutants, siteKey } from '../break-mutants.mjs';
import { enumerate } from '../value-mutants.mjs';

const FILE = 'lib/lapack/dfoo/lib/base.js';

// One routine before and after bin/codemod-builtin-math.mjs, with a loop whose break the gate mutates.
const BEFORE = [
	"import abs from '@stdlib/math/base/special/abs/lib/index.js';",
	"import isnan from '@stdlib/math/base/assert/is-nan/lib/index.js';",
	"import FLOAT64_MAX from '@stdlib/constants/float64/max/lib/index.js';",
	'function dfoo( N, x ) {',
	'	let best = FLOAT64_MAX;',
	'	let i;',
	'	for ( i = 0; i < N; i++ ) {',
	'		if ( isnan( x[ i ] ) ) {',
	'			break;',
	'		}',
	'		if ( abs( x[ i ] ) < best ) {',
	'			best = abs( x[ i ] );',
	'		}',
	'	}',
	'	if ( best > 1.0 ) {',
	'		best = 1.0;',
	'	}',
	'	return best;',
	'}',
	'export default dfoo;',
	''
].join( '\n' );
const AFTER = BEFORE.split( '\n' ).filter( ( l ) => !l.startsWith( 'import' ) ).join( '\n' ).replace( /\babs\(/g, 'Math.abs(' ).replace( /\bisnan\(/g, 'Number.isNaN(' ).replace( /FLOAT64_MAX/g, 'Number.MAX_VALUE' );

function breakKeys( src ) {
	return sites( src ).flatMap( ( s ) => mutants( src, s ).map( ( m ) => siteKey( FILE, src, s, m ) ) ).sort();
}

function valueKeys( src ) {
	return enumerate( src, FILE ).map( ( m ) => m.key ).sort();
}

test( 'importRenames maps each default import of a builtin module to the builtin', () => {
	assert.deepEqual( [ ...importRenames( BEFORE ) ], [ [ 'abs', 'Math.abs' ], [ 'isnan', 'Number.isNaN' ], [ 'FLOAT64_MAX', 'Number.MAX_VALUE' ] ] );
	assert.equal( importRenames( AFTER ).size, 0 );
});

test( 'canonicalTokens spells a bound import as its builtin, but not a property of the same name', () => {
	const r = importRenames( BEFORE );
	assert.equal( canonicalTokens( 'y = abs( x ) + o.abs', r ), canonicalTokens( 'y = Math.abs( x ) + o.abs' ) );
	assert.equal( canonicalTokens( 'y = abs( x )' ), 'y = abs ( x )', 'without renames: the plain token string' );
});

test( 'the builtin-math codemod leaves both gates\' keys unchanged', () => {
	assert.ok( breakKeys( BEFORE ).length > 0, 'break sites found' );
	assert.ok( valueKeys( BEFORE ).length > 0, 'value mutants found' );
	assert.deepEqual( breakKeys( AFTER ), breakKeys( BEFORE ) );
	assert.deepEqual( valueKeys( AFTER ), valueKeys( BEFORE ) );
});

test( 'a change that is not a builtin rename still changes the keys', () => {
	const edited = AFTER.replace( 'best = Math.abs( x[ i ] );', 'best = Math.abs( x[ i ] ) * 2.0;' );
	assert.notDeepEqual( breakKeys( edited ), breakKeys( AFTER ) );
	const local = AFTER.replace( 'Math.abs( x[ i ] ) < best', 'abs( x[ i ] ) < best' ); // a different `abs`, not the builtin
	assert.notDeepEqual( valueKeys( local ), valueKeys( AFTER ) );
});
