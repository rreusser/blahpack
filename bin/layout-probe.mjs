#!/usr/bin/env node

/**
* Layout probe (ticket 0005): replays each module's recorded `strided.js`
* calls with every array moved to a nonzero offset, then with its strides
* doubled, in poisoned storage, and requires the original call's results.
* A routine that ignores a stride or offset it declares fails. See
* test/harness/layout-probe.js.
*
* Usage:
*   node bin/layout-probe.mjs <routine> [...] [--check] [--json]
*   node bin/layout-probe.mjs --all [--check] [--json]
*   node bin/layout-probe.mjs --changed [--base <ref>] [--check] [--json]
*
* Results are cached per module (bin/lib/corpus.mjs; `--no-cache`,
* `--jobs <n>`).
*
* `--check` exits 1 on any finding or error.
*/

import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { ROOT, moduleDir, selectRoutines, isWorker, workerMain, runCorpus } from './lib/corpus.mjs';
import { probeLayout } from '../test/harness/layout-probe.js';

const ENTRY = fileURLToPath( import.meta.url );
const HARNESS = path.join( ROOT, 'test', 'harness' );

function failed( r ) {
	return Boolean( r.error ) || r.findings.length > 0;
}

async function main() {
	const argv = process.argv.slice( 2 );
	const flag = ( f ) => argv.includes( f );
	const routines = selectRoutines( argv, 'layout-probe' );
	if ( routines === null ) {
		process.exit( 2 );
	}
	const results = ( await runCorpus( { 'tool': 'layout-probe', 'entry': ENTRY, 'extraFiles': [ 'replay-record.mjs' ].map( ( f ) => path.join( HARNESS, f ) ), 'env': [ 'LAYOUT_PROBE_CALLS', 'REPLAY_MAX' ], 'routines': routines, 'argv': argv } ) ).map( ( r ) => Object.assign( { 'findings': [], 'calls': 0, 'variants': 0, 'skipped': {} }, r ) );
	if ( flag( '--json' ) ) {
		console.log( JSON.stringify( results, null, 1 ) );
	} else {
		results.forEach( ( r ) => {
			if ( r.error ) {
				console.log( 'ERROR     ' + r.routine + ': ' + r.error );
			}
			r.findings.forEach( ( f ) => console.log( 'FINDING   ' + r.routine + '  ' + f.variant + ': ' + f.detail + ( f.call ? '\n            call: ' + f.call : '' ) ) );
		});
		const probed = results.filter( ( r ) => r.probed );
		console.log( '\n' + probed.length + ' modules probed, ' + probed.filter( ( r ) => r.calls === 0 ).length + ' with no replayable call, ' + results.filter( failed ).length + ' failing' );
	}
	if ( flag( '--check' ) && results.some( failed ) ) {
		process.exit( 1 );
	}
}

if ( isWorker() ) {
	workerMain( ( r ) => probeLayout( moduleDir( r ) ) );
} else {
	main();
}
