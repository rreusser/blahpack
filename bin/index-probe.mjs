#!/usr/bin/env node

/**
* Index-base probe (CONVENTIONS S12; tickets 0173, 0098): checks at run time
* that each routine treats its index arguments with the base its spec
* declares, which the wrapper validators, the generated docs and
* bin/twin-index-base.mjs all trust. See test/harness/index-probe.js.
*
* -   Scalar indices (spec `index: true`): each is probed, on the module's own
*     recorded `strided.js` calls relocated into poisoned storage, at both ends
*     of its declared range (the routine must stay inside its storage) and
*     just past the end it bounds (it must leave it). IL and IU, which select
*     eigenvalues by count, are checked against the same call with
*     `range = 'all'` instead.
* -   Index arrays (spec `base: 0`, written by the routine): every entry written
*     lies in its declared range, or is the `none` value or a `~p` block entry.
*
* Usage:
*   node bin/index-probe.mjs <routine> [...] [--check] [--json]
*   node bin/index-probe.mjs --all [--check] [--json]
*   node bin/index-probe.mjs --changed [--base <ref>] [--check] [--json]
*
* Only modules whose spec has an index scalar or a written index array are
* probed; others report nothing. Results are cached per module
* (bin/lib/corpus.mjs; `--no-cache`, `--jobs <n>`).
*
* `--check` exits 1 on any finding or error, or when an index end is never
* probed (no recorded call reaches it).
*/

import path from 'node:path';
import { spawnSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';
import { ROOT, moduleDir, allRoutines, selectRoutines, isWorker, workerMain, runCorpus } from './lib/corpus.mjs';
import { probeModule } from '../test/harness/index-probe.js';

const ENTRY = fileURLToPath( import.meta.url );
const HARNESS = path.join( ROOT, 'test', 'harness' );

function failed( r ) {
	return Boolean( r.error ) || r.findings.length > 0 || r.unprobed.length > 0;
}

/**
* `--changed` selects modules whose files changed. The probe checks what the
* spec declares, so a changed `spec/<routine>.json` selects its module too,
* and a change to the probe itself (or to bin/spec-gen, which writes every
* spec's `base`) selects every module.
*
* @private
* @param {Array<string>} argv - arguments
* @param {Array<string>} routines - changed modules
* @returns {Array<string>} routines to probe
*/
function withSpecChanges( argv, routines ) {
	const bi = argv.indexOf( '--base' );
	const base = ( bi >= 0 ) ? argv[ bi + 1 ] : 'origin/main';
	const run = ( args ) => spawnSync( 'git', args, { 'cwd': ROOT, 'encoding': 'utf8' } ).stdout || '';
	const mb = run( [ 'merge-base', 'HEAD', base ] ).trim();
	if ( !mb ) {
		return routines;
	}
	const files = run( [ 'diff', '--name-only', mb ] ).split( '\n' ).concat( run( [ 'ls-files', '--others', '--exclude-standard', 'spec/', 'bin/', 'test/harness/' ] ).split( '\n' ) );
	if ( files.some( ( f ) => f === 'bin/index-probe.mjs' || f === 'test/harness/index-probe.js' || f.startsWith( 'bin/spec-gen/' ) ) ) {
		return allRoutines();
	}
	const out = new Set( routines );
	files.forEach( ( f ) => {
		const m = /^spec\/(?:overrides\/)?([a-z0-9_]+)\.json$/.exec( f );
		if ( m && moduleDir( m[ 1 ] ) ) {
			out.add( m[ 1 ] );
		}
	});
	return [ ...out ].sort();
}

async function main() {
	const argv = process.argv.slice( 2 );
	const flag = ( f ) => argv.includes( f );
	let routines = selectRoutines( argv, 'index-probe' );
	if ( routines === null ) {
		process.exit( 2 );
	}
	if ( flag( '--changed' ) ) {
		routines = withSpecChanges( argv, routines );
	}
	const results = ( await runCorpus( { 'tool': 'index-probe', 'entry': ENTRY, 'extraFiles': [ 'replay-record.mjs' ].map( ( f ) => path.join( HARNESS, f ) ), 'env': [ 'INDEX_PROBE_CALLS', 'REPLAY_MAX' ], 'routines': routines, 'argv': argv } ) ).map( ( r ) => Object.assign( { 'findings': [], 'unprobed': [], 'indices': [], 'arrays': [] }, r ) );
	const probed = results.filter( ( r ) => r.error || r.indices.length || r.arrays.length || ( r.inArrays || [] ).length );
	if ( flag( '--json' ) ) {
		console.log( JSON.stringify( probed, null, 1 ) );
	} else {
		probed.forEach( ( r ) => {
			if ( r.error ) {
				console.log( 'ERROR     ' + r.routine + ': ' + r.error );
			}
			r.findings.forEach( ( f ) => console.log( 'FINDING   ' + r.routine + '  ' + f.param + ': ' + f.detail + ( f.call ? '\n            call: ' + f.call : '' ) ) );
			if ( r.unprobed.length ) {
				console.log( 'UNPROBED  ' + r.routine + ': ' + r.unprobed.join( ', ' ) + ' (no recorded call reaches ' + ( ( r.unprobed.length > 1 ) ? 'them' : 'it' ) + '; skipped: ' + JSON.stringify( r.skipped || {} ) + ')' );
			}
		});
		console.log( '\n' + probed.length + ' modules with index arguments, ' + probed.filter( failed ).length + ' failing' );
	}
	if ( flag( '--check' ) && probed.some( failed ) ) {
		process.exit( 1 );
	}
}

if ( isWorker() ) {
	workerMain( ( r ) => probeModule( moduleDir( r ) ) );
} else {
	main();
}
