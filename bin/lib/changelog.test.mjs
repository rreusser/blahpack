/**
* Tests of the changelog rules (CONVENTIONS R1–R3, bin/lib/changelog.mjs).
*/

import test from 'node:test';
import assert from 'node:assert/strict';
import { lint, userFacing, optOut, prCheck, release } from './changelog.mjs';

const HEAD = '# Changelog\n\nIntro.\n\n';

function log( ...sections ) {
	return HEAD + sections.join( '\n' ) + '\n';
}

const EMPTY = log( '## [Unreleased]\n' );
const ONE = log( '## [Unreleased]\n\n### Fixed\n\n- `zhpmv`: read one element before `x` when `strideX < 0`.\n' );
const PKG = JSON.stringify( { 'name': 'p', 'version': '0.1.0', 'scripts': { 'a': 'x' }, 'exports': { '.': './i.js' } }, null, '\t' );

test( 'lint: a well-formed changelog passes', () => {
	assert.deepEqual( lint( EMPTY ), [] );
	assert.deepEqual( lint( ONE ), [] );
	assert.deepEqual( lint( log(
		'## [Unreleased]\n',
		'## [0.2.0] - 2026-12-01\n\nSummary prose is allowed here.\n\n### Added\n\n- `dgesvd`: SVD.\n\n### Fixed\n\n- `dlarfb`: wrong\n  result when `k > n`.\n',
		'## [0.1.0] - 2026-11-01\n\n### Added\n\n- First release.\n'
	) ), [] );
});

test( 'lint: shape errors', () => {
	const cases = [
		[ '# Changes\n\n## [Unreleased]\n', /first line/ ],
		[ log( '## [0.1.0] - 2026-01-01\n\n### Added\n\n- x\n' ), /\[Unreleased\]/ ],
		[ log( '## [Unreleased]\n', '## 0.1.0\n' ), /X\.Y\.Z/ ],
		[ log( '## [Unreleased]\n', '## [0.1.0] - 2026-01-01\n\n### Added\n\n- a\n', '## [0.2.0] - 2025-01-01\n\n### Added\n\n- b\n' ), /newest release first/ ],
		[ log( '## [Unreleased]\n', '## [0.2.0] - 2026-01-01\n\n### Added\n\n- a\n', '## [0.1.0] - 2026-02-01\n\n### Added\n\n- b\n' ), /later than/ ],
		[ log( '## [Unreleased]\n\n### Bugfixes\n\n- a\n' ), /not one of/ ],
		[ log( '## [Unreleased]\n\n### Fixed\n\n- a\n\n### Added\n\n- b\n' ), /out of order/ ],
		[ log( '## [Unreleased]\n\n### Fixed\n\n### Added\n\n- b\n' ), /no entries/ ],
		[ log( '## [Unreleased]\n\n- a\n' ), /under a `###` heading/ ],
		[ log( '## [Unreleased]\n\n### Fixed\n\n* a\n' ), /`- ` list items/ ],
		[ log( '## [Unreleased]\n\n### Fixed\n\nprose\n' ), /indented continuation/ ],
		[ log( '## [Unreleased]\n\n#### Deep\n' ), /only `##` and `###`/ ]
	];
	cases.forEach( ( [ text, re ] ) => {
		const errs = lint( text );
		assert.ok( errs.some( ( e ) => re.test( e ) ), re + ' not in ' + JSON.stringify( errs ) );
	});
});

test( 'lint: entries that describe tooling are rejected (R3)', () => {
	[
		'fixed per ticket 0123',
		'the CI job now passes',
		'new lint rule for loops',
		'conformance check passes',
		'ran the codemod',
		'updated fixtures',
		'found by the harness',
		'killed a surviving mutant',
		'edited `bin/gen-exports.js`',
		'loop bound in base.js'
	].forEach( ( t ) => {
		const errs = lint( log( '## [Unreleased]\n\n### Fixed\n\n- `dgemm`: ' + t + '.\n' ) );
		assert.ok( errs.some( ( e ) => /R3/.test( e ) ), t );
	});
	// A continuation line is part of the entry.
	assert.ok( lint( log( '## [Unreleased]\n\n### Fixed\n\n- `dgemm`: wrong\n  result (ticket 0001).\n' ) ).some( ( e ) => /R3/.test( e ) ) );
	// Ordinary words that merely contain those letters pass.
	assert.deepEqual( lint( log( '## [Unreleased]\n\n### Fixed\n\n- `dlasq2`: linear convergence test used the wrong epsilon; `dlacpy` copies the specified triangle.\n' ) ), [] );
});

test( 'userFacing: by path', () => {
	const facing = userFacing( [
		'lib/lapack/dgesvd/lib/base.js',
		'lib/lapack/dgesvd/test/test.js',
		'lib/lapack/dgesvd/README.md',
		'lib/lapack/dgesvd/benchmark/benchmark.js',
		'lib/util.js',
		'lib/util.test.js',
		'index.js',
		'bin/build-esm.mjs',
		'bin/tickets.js',
		'lint/rules/x/rule.cjs',
		'types/jsdoc-aliases.d.ts',
		'docs/changelog.md',
		'CHANGELOG.md'
	], null, null ).map( ( f ) => f.split( ' ' )[ 0 ] );
	assert.deepEqual( facing, [ 'lib/lapack/dgesvd/lib/base.js', 'lib/util.js', 'index.js', 'bin/build-esm.mjs', 'types/jsdoc-aliases.d.ts' ] );
});

test( 'userFacing: package.json by field', () => {
	const scriptsOnly = PKG.replace( '"x"', '"y"' );
	assert.deepEqual( userFacing( [ 'package.json' ], PKG, scriptsOnly ), [] );
	const version = PKG.replace( '0.1.0', '0.2.0' );
	assert.deepEqual( userFacing( [ 'package.json' ], PKG, version ), [] );
	const exp = PKG.replace( './i.js', './j.js' );
	assert.deepEqual( userFacing( [ 'package.json' ], PKG, exp ), [ 'package.json `exports`' ] );
});

test( 'optOut: the PR description line', () => {
	assert.equal( optOut( 'Summary.\n\nChangelog: none — comment-only change\n' ), 'comment-only change' );
	assert.equal( optOut( 'changelog: none - refactor, bit-identical' ), 'refactor, bit-identical' );
	assert.equal( optOut( '- **Changelog: none** (JSDoc wording)' ), 'JSDoc wording' );
	assert.equal( optOut( 'Changelog: none' ), '' );
	assert.equal( optOut( 'Changelog: none —   ' ), '' );
	assert.equal( optOut( 'No changelog line here.' ), null );
	assert.equal( optOut( 'The changelog: none of this matters' ), null );
	assert.equal( optOut( '' ), null );
});

test( 'prCheck: R1', () => {
	const code = [ 'lib/blas/zhpmv/lib/base.js' ];
	const base = { 'baseLog': EMPTY, 'basePkg': PKG, 'headPkg': PKG, 'body': '' };
	// Tooling only: nothing needed.
	assert.equal( prCheck( Object.assign( {}, base, { 'files': [ 'bin/tickets.js' ], 'headLog': EMPTY } ) ).ok, true );
	// User-facing with no entry: fails.
	assert.equal( prCheck( Object.assign( {}, base, { 'files': code, 'headLog': EMPTY } ) ).ok, false );
	// With an entry: passes.
	const r = prCheck( Object.assign( {}, base, { 'files': code, 'headLog': ONE } ) );
	assert.equal( r.ok, true );
	assert.equal( r.added.length, 1 );
	// An entry that was already there does not count again.
	assert.equal( prCheck( Object.assign( {}, base, { 'files': code, 'baseLog': ONE, 'headLog': ONE } ) ).ok, false );
	// No changelog at the merge-base.
	assert.equal( prCheck( Object.assign( {}, base, { 'files': code, 'baseLog': null, 'headLog': ONE } ) ).ok, true );
	// Opt-out with a reason: passes; without: fails, with a message.
	assert.equal( prCheck( Object.assign( {}, base, { 'files': code, 'headLog': EMPTY, 'body': 'Changelog: none — comment typo' } ) ).ok, true );
	const bare = prCheck( Object.assign( {}, base, { 'files': code, 'headLog': EMPTY, 'body': 'Changelog: none' } ) );
	assert.equal( bare.ok, false );
	assert.match( bare.errs[ 0 ], /without a reason/ );
	// A bare opt-out fails even when no entry is needed: the line is wrong.
	assert.equal( prCheck( Object.assign( {}, base, { 'files': [ 'bin/x.js' ], 'headLog': EMPTY, 'body': 'Changelog: none' } ) ).ok, false );
	// A release passes.
	const cut = release( ONE, '0.2.0', '2026-12-06' );
	assert.equal( prCheck( Object.assign( {}, base, { 'files': [ 'package.json', 'CHANGELOG.md' ], 'baseLog': ONE, 'headLog': cut } ) ).ok, true );
});

test( 'release: cuts Unreleased into a version', () => {
	const cut = release( ONE, '0.2.0', '2026-12-06' );
	assert.deepEqual( lint( cut ), [] );
	assert.match( cut, /## \[Unreleased\]\n\n## \[0\.2\.0\] - 2026-12-06\n\n### Fixed\n\n- `zhpmv`/ );
	assert.throws( () => release( EMPTY, '0.2.0', '2026-12-06' ), /nothing to release/ );
	assert.throws( () => release( ONE, '0.2', '2026-12-06' ), /X\.Y\.Z/ );
	assert.throws( () => release( ONE, '0.2.0', 'today' ), /YYYY-MM-DD/ );
	const again = cut.replace( '## [Unreleased]\n', '## [Unreleased]\n\n### Added\n\n- `dnew`: x.\n' );
	assert.throws( () => release( again, '0.2.0', '2026-12-07' ), /not newer/ );
	assert.deepEqual( lint( release( again, '0.3.0', '2026-12-07' ) ), [] );
});
