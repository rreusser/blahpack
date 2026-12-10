#!/usr/bin/env node
/**
* Moves small per-call real scratch out of base.js functions (ticket 0171):
*
*   const cs = new Float64Array( 1 );          (a top-level `const` of a module function)
*   t = new Int32Array( 4 );                   (an assignment statement to a `let` of that function)
*
* with a literal length of at most 8 becomes a module-level array that the local name is bound to, zeroed
* where it was allocated, so every call still starts from zeros. Only the allocation changes, so the lines
* that use the array keep their text:
*
*   const CS = new Float64Array( 1 );          (module level)
*   ...
*   const cs = CS;
*   cs[ 0 ] = 0.0;
*
* The zeroing is left out where it is provably dead: a definite-assignment pass shows every element is
* written before it is read on every path, by `x[ k ] = <expr>` or (length 1) as the argument of a routine
* that, on every path, stores to that parameter before it reads it and before it returns.
*
* An array qualifies when its function uses it only as `x[ i ]`, as an argument of an imported function or
* of a function of the module, or through `.fill`. Function declarations nested in a module function are
* handled too when they are only ever called (never passed or returned). Skipped: functions on a call cycle
* within the module (a recursive call would overwrite the array while it is live) and modules that take a
* callback (`@param {Function}`: user code could re-enter them). bin/check-complex-scalars.mjs checks the
* conditions that make this safe across modules.
*
*   node bin/codemod-real-scratch.mjs [--write] [--list-skipped] [files...]
*   WHY=1 node bin/codemod-real-scratch.mjs    also prints, for each zeroing kept, the first read that blocked the proof
*/
import fs from 'node:fs';
import path from 'node:path';
import { parse } from 'acorn';
import * as walk from 'acorn-walk';

const argv = process.argv.slice( 2 );
const write = argv.includes( '--write' );
let files = argv.filter( ( x ) => !x.startsWith( '--' ) );
if ( !files.length ) files = fs.globSync( 'lib/*/*/lib/base.js' );
const TYPED = /^(Float64|Int32)Array$/;
const upper = ( v ) => v.replace( /([a-z0-9])([A-Z])/g, '$1_$2' ).toUpperCase();
const parseFile = ( f ) => parse( fs.readFileSync( f, 'utf8' ), { 'ecmaVersion': 'latest', 'sourceType': 'module', 'locations': true } );
const isFn = ( n ) => /^Function(Declaration|Expression)$|^ArrowFunctionExpression$/.test( n.type );
const inBlock = ( b ) => b && /^(BlockStatement|SwitchCase)$/.test( b.type );

const astCache = new Map();
const astOf = ( f ) => { if ( !astCache.has( f ) ) astCache.set( f, parseFile( f ) ); return astCache.get( f ); };
const importsOf = ( f, ast ) => {
	const m = new Map();
	for ( const n of ast.body ) if ( n.type === 'ImportDeclaration' && /\/[^/]+\/lib\/base\.js$/.test( n.source.value ) ) for ( const s of n.specifiers ) if ( s.type === 'ImportDefaultSpecifier' ) m.set( s.local.name, path.join( path.dirname( f ), n.source.value ) );
	return m;
};
const fnDecl = ( ast, name ) => ast.body.find( ( b ) => b.type === 'FunctionDeclaration' && b.id.name === name ) || ast.body.find( ( b ) => b.type === 'ExportNamedDeclaration' && b.declaration && b.declaration.type === 'FunctionDeclaration' && b.declaration.id.name === name )?.declaration;
const waMemo = new Map();

let nHoisted = 0, nZero = 0, nDead = 0;
const skipped = [];

for ( const f of files ) {
	let src = fs.readFileSync( f, 'utf8' );
	if ( !/new (Float64|Int32)Array\( [1-8] \)/.test( src ) ) continue;
	const routine = f.split( '/' )[ 2 ];
	const ast = parse( src, { 'ecmaVersion': 'latest', 'sourceType': 'module', 'locations': true } );
	const where = ( n ) => routine + ':' + n.loc.start.line;
	const callback = /@param \{Function\}/.test( src );
	const imps = importsOf( f, ast );
	const tops = ast.body.map( ( b ) => b.type === 'ExportNamedDeclaration' ? b.declaration : b ).filter( ( b ) => b && b.type === 'FunctionDeclaration' );
	const topNames = new Set( tops.map( ( t ) => t.id.name ) );
	// every binding an import brings in (default, named, namespace)
	const importNames = new Set( ast.body.filter( ( b ) => b.type === 'ImportDeclaration' && b.source.value.startsWith( '.' ) ).flatMap( ( b ) => b.specifiers.map( ( x ) => x.local.name ) ) );
	// units: module-level functions and the function declarations nested in them that are only ever called
	const units = [ ...tops ];
	const nestedNames = new Map(); // name -> declaration
	let dupNested = false;
	walk.fullAncestor( ast, ( n, anc ) => { if ( n.type === 'FunctionDeclaration' && anc.length > 2 && anc.slice( 0, -1 ).some( isFn ) ) { if ( nestedNames.has( n.id.name ) || topNames.has( n.id.name ) ) dupNested = true; nestedNames.set( n.id.name, n ); } } );
	const onlyCalled = new Set();
	for ( const [ nm, decl ] of nestedNames ) {
		let ok = !dupNested;
		walk.fullAncestor( ast, ( id, anc ) => { if ( id.type === 'Identifier' && id.name === nm && id !== decl.id ) { const q = anc[ anc.length - 2 ]; if ( !( q.type === 'CallExpression' && q.callee === id ) ) ok = false; } } );
		if ( ok ) { onlyCalled.add( nm ); units.push( decl ); }
	}
	const unitNames = new Set( units.map( ( u ) => u.id.name ) );
	// call cycles among the units
	const ownerOf = ( node, anc ) => [ ...anc ].reverse().find( ( x ) => x !== node && isFn( x ) );
	const calls = new Map( units.map( ( t ) => [ t.id.name, new Set() ] ) );
	walk.fullAncestor( ast, ( c, anc ) => {
		if ( c.type !== 'CallExpression' || c.callee.type !== 'Identifier' || !unitNames.has( c.callee.name ) ) return;
		// a call inside a nested function counts for every enclosing unit (the nested one may run during it)
		for ( const x of anc ) if ( x.type === 'FunctionDeclaration' && calls.has( x.id.name ) ) calls.get( x.id.name ).add( c.callee.name );
	} );
	const reaches = ( a, b, seen = new Set() ) => { for ( const x of calls.get( a ) || [] ) { if ( x === b ) return true; if ( !seen.has( x ) ) { seen.add( x ); if ( reaches( x, b, seen ) ) return true; } } return false; };
	const idents = new Set(); walk.simple( ast, { Identifier( n ) { idents.add( n.name ); } } );
	const moduleNames = new Set( ast.body.filter( ( b ) => b.type === 'VariableDeclaration' ).flatMap( ( b ) => b.declarations.map( ( d ) => d.id.name ) ) );
	const edits = [];
	const decls = [];
	const taken = new Set();
	const letDrops = new Map(); // let declaration -> declarators to remove
	const declares = ( fnNode, v ) => { let r = fnNode.params.some( ( p ) => p.type === 'Identifier' && p.name === v ); walk.full( fnNode.body, ( n ) => { if ( ( n.type === 'VariableDeclarator' && n.id.type === 'Identifier' && n.id.name === v ) || ( n.type === 'FunctionDeclaration' && n.id.name === v ) ) r = true; } ); return r; };

	for ( const fn of units ) {
		const sites = []; // { v, node, kind: 'const'|'assign', stmt, list }
		walk.fullAncestor( fn, ( n, anc ) => {
			if ( n.type !== 'NewExpression' || !TYPED.test( n.callee.name ) ) return;
			const a0 = n.arguments[ 0 ];
			if ( n.arguments.length !== 1 || !a0 || a0.type !== 'Literal' || typeof a0.value !== 'number' || a0.value < 1 || a0.value > 8 ) return;
			if ( ownerOf( n, anc ) !== fn ) { if ( !anc.slice( anc.indexOf( fn ) + 1 ).some( ( x ) => units.includes( x ) ) ) skipped.push( where( n ) + ' in a nested function that is not only called' ); return; }
			const p = anc[ anc.length - 2 ], d = anc[ anc.length - 3 ], blk = anc[ anc.length - 4 ];
			if ( p.type === 'VariableDeclarator' && p.init === n && d.kind === 'const' && d.declarations.length === 1 && blk === fn.body ) sites.push( { v: p.id.name, node: n, kind: 'const', stmt: d, list: blk.body } );
			else if ( p.type === 'AssignmentExpression' && p.right === n && p.operator === '=' && p.left.type === 'Identifier' && d.type === 'ExpressionStatement' && inBlock( blk ) ) sites.push( { v: p.left.name, node: n, kind: 'assign', stmt: d, list: blk.type === 'SwitchCase' ? blk.consequent : blk.body } );
			else skipped.push( where( n ) + ' not a top-level const or an assignment statement' );
		} );
		if ( !sites.length ) continue;
		if ( callback ) { sites.forEach( ( s ) => skipped.push( where( s.node ) + ' module takes a callback' ) ); continue; }
		if ( reaches( fn.id.name, fn.id.name ) ) { sites.forEach( ( s ) => skipped.push( where( s.node ) + ' ' + fn.id.name + ' is on a call cycle' ) ); continue; }
		const byVar = new Map();
		for ( const s of sites ) { if ( !byVar.has( s.v ) ) byVar.set( s.v, [] ); byVar.get( s.v ).push( s ); }
		for ( const [ v, ss ] of byVar ) {
			const shape = ss[ 0 ].node.callee.name + ':' + ss[ 0 ].node.arguments[ 0 ].value;
			const why = ( r ) => skipped.push( where( ss[ 0 ].node ) + ' ' + v + ': ' + r );
			if ( ss.some( ( s ) => s.node.callee.name + ':' + s.node.arguments[ 0 ].value !== shape ) ) { why( 'allocated with different shapes' ); continue; }
			if ( ss[ 0 ].kind === 'const' && ss.length > 1 ) { why( 'declared twice' ); continue; }
			let bad = null, letDecl = null;
			const refIds = [];
			walk.fullAncestor( fn, ( id, a2 ) => {
				if ( bad || id.type !== 'Identifier' || id.name !== v ) return;
				const inner = a2.slice( a2.indexOf( fn ) + 1 ).filter( isFn );
				if ( inner.some( ( g ) => g.type === 'FunctionDeclaration' && g.id === id ) ) return;
				if ( inner.some( ( g ) => declares( g, v ) ) ) return; // another binding
				if ( inner.some( ( g ) => g.type !== 'FunctionDeclaration' || !onlyCalled.has( g.id.name ) ) ) { bad = 'referenced from a nested function that is not only called'; return; }
				const q = a2[ a2.length - 2 ], r = a2[ a2.length - 3 ];
				refIds.push( id );
				if ( ss.some( ( s ) => ( s.kind === 'const' && q.type === 'VariableDeclarator' && q.id === id && q.init === s.node ) || ( s.kind === 'assign' && q.type === 'AssignmentExpression' && q.left === id && q.right === s.node ) ) ) return;
				if ( ss[ 0 ].kind === 'assign' && q.type === 'VariableDeclarator' && q.id === id && !q.init && r.kind === 'let' && !letDecl && !inner.length ) { letDecl = [ q, r ]; return; }
				if ( q.type === 'VariableDeclarator' && q.id === id ) { bad = 'declared again'; return; }
				if ( q.type === 'MemberExpression' && q.object === id && q.computed ) return;
				if ( q.type === 'MemberExpression' && q.object === id && !q.computed && q.property.name === 'fill' && r.type === 'CallExpression' && r.callee === q ) return;
				if ( q.type === 'CallExpression' && q.arguments.includes( id ) && q.callee.type === 'Identifier' && ( importNames.has( q.callee.name ) || topNames.has( q.callee.name ) || onlyCalled.has( q.callee.name ) ) ) return;
				if ( q.type === 'CallExpression' && q.arguments.includes( id ) && q.callee.type === 'MemberExpression' && q.callee.object.type === 'Identifier' && importNames.has( q.callee.object.name ) ) return;
				bad = 'used as ' + q.type + ( q.type === 'CallExpression' ? ' argument of ' + ( q.callee.name || q.callee.property?.name ) : '' );
			} );
			if ( bad ) { why( bad ); continue; }
			if ( ss[ 0 ].kind === 'assign' && !letDecl ) { why( 'no `let` declaration in the function' ); continue; }

			let name = upper( v );
			if ( v.length === 1 || name === v || idents.has( name ) || moduleNames.has( name ) || taken.has( name ) ) name = upper( v ) + '_' + upper( fn.id.name );
			if ( idents.has( name ) || moduleNames.has( name ) || taken.has( name ) ) { why( 'name clash' ); continue; }
			taken.add( name );
			const [ type, size ] = shape.split( ':' );
			const zero = type === 'Int32Array' ? '0' : '0.0';
			decls.push( `const ${name} = new ${type}( ${size} );` );
			// the local name stays: only the allocation becomes a binding to the module-level array
			for ( const s of ss ) {
				const nested = refIds.some( ( id ) => { let inside = false; walk.simple( fn.body, { FunctionDeclaration( g ) { if ( g.start <= id.start && id.end <= g.end ) inside = true; } } ); return inside; } );
				const dead = deadZero( s, v, Number( size ), nested ? fn : null );
				const indent = src.slice( src.lastIndexOf( '\n', s.stmt.start ) + 1, s.stmt.start );
				const bind = ( s.kind === 'const' ? 'const ' : '' ) + v + ' = ' + name + ';';
				if ( dead ) { nDead++; edits.push( { s: s.stmt.start, e: s.stmt.end, t: bind, whole: true } ); }
				else { nZero++; edits.push( { s: s.stmt.start, e: s.stmt.end, t: bind + '\n' + indent + ( Number( size ) === 1 ? `${v}[ 0 ] = ${zero};` : `${v}.fill( ${zero} );` ), whole: true } ); }
			}

			nHoisted++;
		}
	}
	for ( const [ ld, drop ] of letDrops ) {
		const keep = ld.declarations.filter( ( q ) => !drop.has( q ) );
		if ( keep.length ) { edits.push( { s: ld.start, e: ld.end, t: 'let ' + keep.map( ( q ) => src.slice( q.start, q.end ) ).join( ', ' ) + ';', whole: true } ); continue; }
		let st = src.lastIndexOf( '\n', ld.start ); const prev = src.slice( src.lastIndexOf( '\n', st - 1 ) + 1, st ); if ( /^\s*\/\*\* @type .*\*\/$/.test( prev ) ) st = src.lastIndexOf( '\n', st - 1 );
		edits.push( { s: st, e: ld.end, t: '', whole: true } );
	}
	if ( !edits.length ) continue;
	// whole-statement edits replace the identifier edits inside them
	const wholes = edits.filter( ( e ) => e.whole || e.drop );
	const final = edits.filter( ( e ) => e.whole || e.drop || !wholes.some( ( w ) => w.s <= e.s && e.e <= w.e ) );
	final.sort( ( a, b ) => b.s - a.s || b.e - a.e );
	for ( const e of final ) src = src.slice( 0, e.s ) + e.t + src.slice( e.e );
	const block = '// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read\n' + decls.join( '\n' ) + '\n';
	if ( src.includes( '// VARIABLES //\n' ) ) {
		const v = src.indexOf( '// VARIABLES //\n' );
		const next = src.slice( v + 16 ).search( /\n\n\/\/ [A-Z]+ \/\/\n/ );
		if ( next < 0 ) { skipped.push( routine + ': VARIABLES section has no following section; file not written' ); continue; }
		const at = v + 16 + next;
		src = src.slice( 0, at ) + '\n' + block.trimEnd() + '\n' + src.slice( at );
	} else if ( src.includes( '\n// MAIN //\n' ) ) src = src.replace( '\n// MAIN //\n', '\n// VARIABLES //\n\n' + block + '\n\n// MAIN //\n' );
	else if ( src.includes( '\n// FUNCTIONS //\n' ) ) src = src.replace( '\n// FUNCTIONS //\n', '\n// VARIABLES //\n\n' + block + '\n\n// FUNCTIONS //\n' );
	else { skipped.push( routine + ': no MAIN section; file not written' ); continue; }
	if ( write ) fs.writeFileSync( f, src );

	/**
	* Whether the zeroing at site `s` is dead: on every path from it, each element of `v` is written before it
	* is read (function-level `const`: to the end of the function; assignment: to the end of its statement list,
	* which must then have written it all).
	*/
	/**
	* Whether a statement contains a break or continue that leaves it (one not inside a loop, or for break a
	* switch, of its own).
	*/
	function leavesList( x ) {
		let r = false;
		walk.fullAncestor( x, ( n, anc ) => {
			if ( !/^(Break|Continue)Statement$/.test( n.type ) ) return;
			const inner = anc.slice( anc.indexOf( x ), -1 );
			const loop = inner.some( ( a ) => /^(For|ForIn|ForOf|While|DoWhile)Statement$/.test( a.type ) );
			const sw = inner.some( ( a ) => a.type === 'SwitchStatement' );
			if ( n.label || !( loop || ( n.type === 'BreakStatement' && sw ) ) ) r = true;
		} );
		return r;
	}

	function deadZero( s, v, size, nestedIn ) {
		const callWrites = ( call, i ) => {
			if ( size !== 1 || call.callee.type !== 'Identifier' ) return false;
			const nm = call.callee.name;
			if ( imps.has( nm ) ) { const g = imps.get( nm ); const r = path.basename( path.dirname( path.dirname( g ) ) ); return writesAll( g, r, i, call ); }
			if ( topNames.has( nm ) ) return writesAll( f, nm, i, call );
			return false;
		};
		const ctx = { v, size, callWrites, onExit: null, bad: false, nestedReads: null };
		// nested functions that read it run at their calls: any such call needs it fully written first
		if ( nestedIn ) { ctx.nestedReads = new Set(); walk.simple( nestedIn.body, { FunctionDeclaration( g ) { ctx.nestedReads.add( g.id.name ); } } ); }
		const rest = s.list.slice( s.list.indexOf( s.stmt ) + 1 );
		// an assignment's list is left early by break/continue into code this pass does not see
		if ( s.kind === 'assign' && rest.some( leavesList ) ) return false;
		const out = flowList( rest, new Set(), ctx );
		if ( process.env.WHY && ( ctx.bad || ( s.kind === 'assign' && out.size !== size ) ) ) console.log( 'KEEP', where( s.node ), v, ctx.bad ? 'read at line ' + ctx.at.loc.start.line + ': ' + src.slice( ctx.at.start, Math.min( ctx.at.end, ctx.at.start + 70 ) ).replace( /\s+/g, ' ' ) : 'list ends unwritten' );
		if ( ctx.bad ) return false;
		return s.kind === 'const' || out.size === size;
	}
}

/**
* Whether function `fname` of file `f` stores to element 0 of its (length-1, write-only) parameter `idx` on every
* path that returns or ends.
*/
function writesAll( f, fname, idx, call, outerZero ) {
	const ast0 = astOf( f );
	const fn0 = fnDecl( ast0, fname );
	if ( !fn0 ) return false;
	// parameters the call pins to 0 (a literal 0, or a name the caller itself knows is 0) and the callee never reassigns
	const zero = new Set();
	if ( call ) {
		const assigned = new Set(); walk.simple( fn0.body, { AssignmentExpression( a ) { if ( a.left.type === 'Identifier' ) assigned.add( a.left.name ); }, UpdateExpression( u ) { if ( u.argument.type === 'Identifier' ) assigned.add( u.argument.name ); } } );
		call.arguments.forEach( ( a, j ) => { const p = fn0.params[ j ]; if ( p && p.type === 'Identifier' && !assigned.has( p.name ) && ( ( a.type === 'Literal' && a.value === 0 ) || ( a.type === 'Identifier' && outerZero && outerZero.has( a.name ) ) ) ) zero.add( p.name ); } );
	}
	const key = f + '#' + fname + '#' + idx + '#' + [ ...zero ].sort().join( ',' );
	if ( waMemo.has( key ) ) return waMemo.get( key );
	waMemo.set( key, false );
	const ast = astOf( f );
	const fn = fnDecl( ast, fname );
	if ( !fn || !fn.params[ idx ] || fn.params[ idx ].type !== 'Identifier' ) return false;
	// a nested function that uses the parameter runs at calls this pass does not follow
	let nestedUse = false;
	walk.simple( fn.body, { Function( g ) { walk.simple( g, { Identifier( n ) { if ( n.name === fn.params[ idx ].name ) nestedUse = true; } } ); } } );
	if ( nestedUse ) return false;
	const imps = importsOf( f, ast );
	const ctxZero = zero;
	const callWrites = ( call, i ) => {
		if ( call.callee.type !== 'Identifier' ) return false;
		const nm = call.callee.name;
		if ( imps.has( nm ) ) { const g = imps.get( nm ); return writesAll( g, path.basename( path.dirname( path.dirname( g ) ) ), i, call, ctxZero ); }
		if ( fnDecl( ast, nm ) ) return writesAll( f, nm, i, call, ctxZero );
		return false;
	};
	let ok = true;
	const ctx = { v: fn.params[ idx ].name, size: 1, callWrites, onExit: ( st ) => { if ( !st.has( 0 ) ) ok = false; }, bad: false, zero };
	const end = flowList( fn.body.body, new Set(), ctx );
	if ( !end.has( 0 ) ) ok = false;
	ok = ok && !ctx.bad;
	waMemo.set( key, ok );
	return ok;
}

// DEFINITE ASSIGNMENT //
// A forward pass over statements tracking which elements of array `ctx.v` are surely written. Any reference
// other than `v[ <literal> ] = e`, a read of an element already written, or an argument position `callWrites`
// vouches for, sets `ctx.bad`. Paths that leave (return, break, continue, throw) are treated as continuing,
// which only makes the result smaller, so it stays sound.

function idxOf( p, ctx ) { if ( p.type === 'Literal' ) return p.value; if ( p.type === 'Identifier' && ctx.zero && ctx.zero.has( p.name ) ) return 0; return null; }
function isV( n, ctx ) { return n && n.type === 'Identifier' && n.name === ctx.v; }
function full( st, ctx ) { return st.size >= ctx.size; }
function inter( a, b ) { return new Set( [ ...a ].filter( ( k ) => b.has( k ) ) ); }

function flowList( stmts, st, ctx ) {
	for ( const x of stmts ) { if ( ctx.bad ) return st; st = flowStmt( x, st, ctx ); }
	return st;
}

function bad( ctx, node ) { ctx.bad = true; if ( !ctx.at ) ctx.at = node; }

function flowStmt( n, st, ctx ) {
	if ( !n || ctx.bad ) return st;
	switch ( n.type ) {
	case 'ExpressionStatement': return flowExpr( n.expression, st, ctx );
	case 'VariableDeclaration': for ( const d of n.declarations ) st = flowExpr( d.init, st, ctx ); return st;
	case 'BlockStatement': return flowList( n.body, st, ctx );
	case 'IfStatement': { st = flowExpr( n.test, st, ctx ); const t = flowStmt( n.consequent, new Set( st ), ctx ); const e = n.alternate ? flowStmt( n.alternate, new Set( st ), ctx ) : st; return inter( t, e ); }
	case 'ForStatement': { st = n.init && n.init.type === 'VariableDeclaration' ? flowStmt( n.init, st, ctx ) : flowExpr( n.init, st, ctx ); st = flowExpr( n.test, st, ctx ); const body = flowStmt( n.body, new Set( st ), ctx ); flowExpr( n.update, body, ctx ); return st; }
	case 'WhileStatement': { st = flowExpr( n.test, st, ctx ); flowStmt( n.body, new Set( st ), ctx ); return st; }
	case 'DoWhileStatement': { st = flowStmt( n.body, st, ctx ); return flowExpr( n.test, st, ctx ); }
	case 'ForOfStatement': case 'ForInStatement': { st = flowExpr( n.right, st, ctx ); flowStmt( n.body, new Set( st ), ctx ); return st; }
	case 'ReturnStatement': st = flowExpr( n.argument, st, ctx ); if ( ctx.onExit ) ctx.onExit( st ); return st;
	case 'ThrowStatement': return flowExpr( n.argument, st, ctx );
	case 'LabeledStatement': return flowStmt( n.body, st, ctx );
	case 'SwitchStatement': { st = flowExpr( n.discriminant, st, ctx ); let acc = st; for ( const c of n.cases ) { const cs = flowExpr( c.test, new Set( st ), ctx ); acc = inter( acc, flowList( c.consequent, cs, ctx ) ); } return acc; }
	case 'BreakStatement': case 'ContinueStatement': case 'EmptyStatement': return st;
	case 'FunctionDeclaration': return st; // runs only when called; a call to it is handled below
	default: if ( refs( n, ctx ) ) bad( ctx, n ); return st;
	}
}

function refs( n, ctx ) { let r = false; walk.full( n, ( x ) => { if ( isV( x, ctx ) ) r = true; } ); return r; }

function flowExpr( e, st, ctx ) {
	if ( !e || ctx.bad ) return st;
	switch ( e.type ) {
	case 'Identifier': if ( isV( e, ctx ) ) bad( ctx, e ); return st;
	case 'Literal': case 'ThisExpression': return st;
	case 'AssignmentExpression':
		if ( e.left.type === 'MemberExpression' && e.left.computed && isV( e.left.object, ctx ) ) {
			const lit = idxOf( e.left.property, ctx );
			if ( lit === null ) { st = flowExpr( e.left.property, st, ctx ); if ( !full( st, ctx ) ) bad( ctx, e ); return flowExpr( e.right, st, ctx ); }
			if ( e.operator !== '=' && !st.has( lit ) ) { bad( ctx, e ); return st; }
			st = flowExpr( e.right, st, ctx );
			return new Set( st ).add( lit );
		}
		st = e.left.type === 'MemberExpression' ? flowExpr( e.left.object, flowExpr( e.left.computed ? e.left.property : null, st, ctx ), ctx ) : st;
		return flowExpr( e.right, st, ctx );
	case 'MemberExpression':
		if ( isV( e.object, ctx ) ) {
			if ( !e.computed ) { bad( ctx, e ); return st; }
			if ( idxOf( e.property, ctx ) !== null ) { if ( !st.has( idxOf( e.property, ctx ) ) ) bad( ctx, e ); return st; }
			st = flowExpr( e.property, st, ctx ); if ( !full( st, ctx ) ) bad( ctx, e ); return st;
		}
		st = flowExpr( e.object, st, ctx );
		return e.computed ? flowExpr( e.property, st, ctx ) : st;
	case 'CallExpression': case 'NewExpression': {
		st = flowExpr( e.callee, st, ctx );
		let written = false;
		e.arguments.forEach( ( a, i ) => { if ( isV( a, ctx ) ) { if ( e.type === 'CallExpression' && ctx.callWrites( e, i ) ) written = true; else if ( !full( st, ctx ) ) bad( ctx, e ); } else st = flowExpr( a, st, ctx ); } );
		if ( ctx.nestedReads && e.callee.type === 'Identifier' && ctx.nestedReads.has( e.callee.name ) && !full( st, ctx ) ) bad( ctx, e );
		return written ? new Set( [ 0 ] ) : st;
	}
	case 'ConditionalExpression': { st = flowExpr( e.test, st, ctx ); return inter( flowExpr( e.consequent, new Set( st ), ctx ), flowExpr( e.alternate, new Set( st ), ctx ) ); }
	case 'LogicalExpression': { st = flowExpr( e.left, st, ctx ); flowExpr( e.right, new Set( st ), ctx ); return st; }
	case 'BinaryExpression': return flowExpr( e.right, flowExpr( e.left, st, ctx ), ctx );
	case 'UnaryExpression': case 'UpdateExpression': case 'SpreadElement': case 'AwaitExpression': return flowExpr( e.argument, st, ctx );
	case 'SequenceExpression': for ( const x of e.expressions ) st = flowExpr( x, st, ctx ); return st;
	case 'ArrayExpression': for ( const x of e.elements ) st = flowExpr( x, st, ctx ); return st;
	case 'ObjectExpression': for ( const p of e.properties ) st = flowExpr( p.value || p.argument, st, ctx ); return st;
	case 'TemplateLiteral': for ( const x of e.expressions ) st = flowExpr( x, st, ctx ); return st;
	default: if ( refs( e, ctx ) ) bad( ctx, e ); return st;
	}
}

console.log( `hoisted ${nHoisted} arrays; zeroings kept ${nZero}, dropped as dead ${nDead}` + ( write ? '' : ' (dry run)' ) );
const reasons = {}; for ( const s of skipped ) { const r = s.replace( /^\S+ (\w+: )?/, '' ).replace( /argument of \S+/, 'argument of …' ).replace( /\w+ is on a call cycle/, 'on a call cycle' ); reasons[ r ] = ( reasons[ r ] || 0 ) + 1; }
console.log( 'skipped', skipped.length, reasons );
if ( argv.includes( '--list-skipped' ) ) skipped.forEach( ( s ) => console.log( '  ' + s ) );
