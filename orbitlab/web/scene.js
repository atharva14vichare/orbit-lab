// The 3D view: Earth, paths, markers, labels and launch vehicles.  Nothing here knows about the studies.
import * as THREE from 'three';
import { OrbitControls } from './vendor/OrbitControls.js';
import { Line2 } from './vendor/lines/Line2.js';
import { LineGeometry } from './vendor/lines/LineGeometry.js';
import { LineMaterial } from './vendor/lines/LineMaterial.js';
export { THREE };

export const RE = 6378.137, OMEGA = 7.2921159e-5;
export const V = (x, y, z) => new THREE.Vector3(x / RE, z / RE, -y / RE);          // physics axes -> drawing axes
export const clamp = (x, a, b) => Math.min(Math.max(x, a), b);
const stage = document.getElementById('stage'), canvas = document.getElementById('sky'), names = document.getElementById('labels');

let gl;
try { gl = new THREE.WebGLRenderer({ canvas, antialias: true, powerPreference: 'low-power' }); }
catch (e) { const m = document.getElementById('msg'); m.hidden = false; m.textContent = 'This browser cannot show 3D graphics. Use a current Chrome, Edge, Firefox or Safari with hardware acceleration on.'; throw e; }
export const scene = new THREE.Scene(), cam = new THREE.PerspectiveCamera(36, 1, .002, 400);
const SUN = new THREE.Vector3(.75, .3, -.6).normalize();
scene.add(new THREE.AmbientLight('#ffffff', .7)); { const l = new THREE.DirectionalLight('#fff6e8', 3.2); l.position.copy(SUN); scene.add(l); }

export const view3d = { dirty: true, globe: 0, w: 1, h: 1, ratio: Math.min(devicePixelRatio, 1.75) };
const loaded = []; export const onTexture = f => loaded.push(f);
const tex = (f, srgb) => { const t = new THREE.TextureLoader().load('vendor/' + f, () => { view3d.dirty = true; for (const g of loaded) g(); }); if (srgb) t.colorSpace = THREE.SRGBColorSpace; t.anisotropy = 8; return t; };

/* ---------- Earth ---------- */
export const earth = new THREE.Group(); scene.add(earth);
const VS = 'varying vec2 u0;varying vec3 n0;varying vec3 p0;void main(){u0=uv;n0=normalize(mat3(modelMatrix)*normal);vec4 w=modelMatrix*vec4(position,1.);p0=w.xyz;gl_Position=projectionMatrix*viewMatrix*w;}';
export const dayMap = tex('earth4k.jpg', true);
earth.add(new THREE.Mesh(new THREE.SphereGeometry(1, 144, 96), new THREE.ShaderMaterial({
  uniforms: { day: { value: dayMap }, night: { value: tex('lights.png', true) }, water: { value: tex('water.jpg') }, cloud: { value: tex('clouds.png', true) }, sun: { value: SUN } }, vertexShader: VS,
  fragmentShader: `uniform sampler2D day,night,water,cloud;uniform vec3 sun;varying vec2 u0;varying vec3 n0;varying vec3 p0;
  void main(){vec3 n=normalize(n0),e=normalize(cameraPosition-p0);float s=dot(n,sun),d=smoothstep(-.1,.3,s);
  vec3 c=texture2D(day,u0).rgb*1.02;c=mix(vec3(dot(c,vec3(.3,.59,.11))),c,.86);c+=vec3(.004,.022,.05)*texture2D(water,u0).r;c=c*(.1+.9*max(s,0.));
  c=mix(c*.05+texture2D(night,u0).rgb*vec3(1.,.8,.55)*.6+vec3(.006,.01,.02),c,d);
  float far=smoothstep(.25,1.2,distance(cameraPosition,p0));c=mix(c,vec3(.86)*(.03+max(s,0.)),texture2D(cloud,u0+vec2(.004,.0)).a*.6*far*(.12+.88*d));
  float rim=pow(1.-max(dot(n,e),0.),3.5);c+=vec3(.25,.5,.9)*rim*(.05+.55*d);gl_FragColor=vec4(c,1.);
  #include <colorspace_fragment>
  }` })));
earth.add(new THREE.Mesh(new THREE.SphereGeometry(1.03, 96, 64), new THREE.ShaderMaterial({
  side: THREE.BackSide, transparent: true, depthWrite: false, blending: THREE.AdditiveBlending, uniforms: { sun: { value: SUN } }, vertexShader: VS,
  fragmentShader: `uniform vec3 sun;varying vec3 n0;varying vec3 p0;void main(){vec3 d=normalize(p0-cameraPosition);float b=length(cross(cameraPosition,d));float a=exp(-max(b-1.,0.)*150.)*smoothstep(1.03,1.02,b);
  float s=smoothstep(-.3,.5,dot(normalize(p0),sun));gl_FragColor=vec4(vec3(.25,.52,.9)*a*(.03+.65*s),a);}` })));
{ let seed = 7; const rnd = () => (seed = seed * 16807 % 2147483647) / 2147483647, p = [], c = []; for (let i = 0; i < 2600; i++) { const z = 2 * rnd() - 1, a = 6.283 * rnd(), r = Math.sqrt(1 - z * z), b = .12 + .5 * rnd() ** 7; p.push(180 * r * Math.cos(a), 180 * z, 180 * r * Math.sin(a)); c.push(b, b, b); }
  const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.Float32BufferAttribute(p, 3)); g.setAttribute('color', new THREE.Float32BufferAttribute(c, 3)); scene.add(new THREE.Points(g, new THREE.PointsMaterial({ size: 1.6, sizeAttenuation: false, vertexColors: true }))); }

/* ---------- planets away from the Earth view ---------- */
const marsMap = tex('mars.jpg', true);
/** A globe lit from one side: { root, spin, sun }.  Turn it about its pole with spin.rotation.y. */
export function planet(name, radius) {
  const sun = new THREE.Vector3(1, 0, 0), mars = name === 'mars', spin = new THREE.Mesh(new THREE.SphereGeometry(radius, 96, 64), new THREE.ShaderMaterial({
    uniforms: { map: { value: mars ? marsMap : dayMap }, sea: { value: new THREE.Color(mars ? '#000000' : '#1c4a78') }, sun: { value: sun }, air: { value: new THREE.Color(mars ? '#b98a68' : '#4f8fe0') } }, vertexShader: VS,
    fragmentShader: `uniform sampler2D map;uniform vec3 sun,air,sea;varying vec2 u0;varying vec3 n0;varying vec3 p0;
    void main(){vec3 n=normalize(n0),e=normalize(cameraPosition-p0);float s=dot(n,sun),d=smoothstep(-.08,.25,s);vec3 c=(texture2D(map,u0).rgb*1.15+sea)*(.09+1.1*max(s,0.));
    c+=air*pow(1.-max(dot(n,e),0.),4.)*(.03+.4*d);gl_FragColor=vec4(c,1.);
    #include <colorspace_fragment>
    }` })), root = new THREE.Group(); root.add(spin); add(root); return { root, spin, sun };
}

/* ---------- camera ---------- */
export let ctl;
export function look(pos, target = [0, 0, 0], up = [0, 1, 0]) {
  ctl?.dispose(); cam.up.set(...up); cam.position.set(...pos); ctl = new OrbitControls(cam, canvas); ctl.target.set(...target); ctl.enableDamping = true; ctl.dampingFactor = .12; ctl.enablePan = false; ctl.rotateSpeed = .7; ctl.minDistance = target.some(x => x) ? .04 : 1.15; ctl.maxDistance = 60; ctl.zoomSpeed = .8;
  ctl.addEventListener('change', () => { view3d.dirty = true; }); ctl.update(); view3d.dirty = true;
}

/* ---------- drawing ---------- */
let stuff = [], marks = []; const mats = new Set();
export function add(o, parent = scene) { parent.add(o); stuff.push([o, parent]); return o; }
function material(color, width, opacity, dashed, dash = .03) { const m = new LineMaterial({ color, linewidth: width, transparent: opacity < 1, opacity, dashed, dashSize: dash, gapSize: dash * .83 }); m.resolution.set(view3d.w, view3d.h); mats.add(m); return m; }
export function line(points, color, { width = 1.6, opacity = 1, parent = scene, dashed = false, dash } = {}) {
  if (points.length < 2) return null; const g = new LineGeometry(); g.setPositions(points.flatMap(p => [p.x, p.y, p.z])); const l = new Line2(g, material(color, width, opacity, dashed, dash)); if (dashed) l.computeLineDistances(); l.frustumCulled = false; l.total = points.length - 1; return add(l, parent);
}
export const upTo = (l, k) => { if (l) { l.visible = k >= 1; l.geometry.instanceCount = clamp(Math.floor(k), 0, l.total); } };
/** A path of n pieces whose points are rewritten in place while playing. */
export function ribbon(n, color, width = 1.8, parent = scene) {
  const l = line(Array.from({ length: n + 1 }, () => new THREE.Vector3()), color, { width, parent }), buf = l.geometry.attributes.instanceStart.data, a = buf.array;
  return { line: l, set(f) { for (let i = 0; i <= n; i++) { const p = f(i / n); if (i < n) { a[6 * i] = p.x; a[6 * i + 1] = p.y; a[6 * i + 2] = p.z; } if (i) { a[6 * i - 3] = p.x; a[6 * i - 2] = p.y; a[6 * i - 1] = p.z; } } buf.needsUpdate = true; } };
}
const disc = draw => { const c = document.createElement('canvas'); c.width = c.height = 64; draw(c.getContext('2d')); const t = new THREE.CanvasTexture(c); t.colorSpace = THREE.SRGBColorSpace; return t; };
const RING = disc(g => { g.fillStyle = '#fff'; g.beginPath(); g.arc(32, 32, 9, 0, 7); g.fill(); g.strokeStyle = '#fff'; g.lineWidth = 3.5; g.beginPath(); g.arc(32, 32, 24, 0, 7); g.stroke(); });
const DOT = disc(g => { g.fillStyle = '#04060a'; g.beginPath(); g.arc(32, 32, 28, 0, 7); g.fill(); g.fillStyle = '#fff'; g.beginPath(); g.arc(32, 32, 21, 0, 7); g.fill(); });
const GLOW = disc(g => { const r = g.createRadialGradient(32, 32, 0, 32, 32, 32); r.addColorStop(0, '#ffffff'); r.addColorStop(.18, '#ffffffd0'); r.addColorStop(.4, '#ffffff30'); r.addColorStop(1, '#ffffff00'); g.fillStyle = r; g.fillRect(0, 0, 64, 64); });
/** Screen-sized marker: 'ring' for the spacecraft, 'dot' for other bodies, 'glow' for the Sun and burns. */
export function marker(kind, color, px) { const m = new THREE.Sprite(new THREE.SpriteMaterial({ map: { ring: RING, dot: DOT, glow: GLOW }[kind], color, sizeAttenuation: false, transparent: true, depthWrite: false, ...(kind === 'glow' ? { blending: THREE.AdditiveBlending } : {}) })); m.px = px; add(m); resize1(m); return m; }
const resize1 = m => m.scale.setScalar(m.px * 2 * Math.tan(cam.fov * Math.PI / 360) / view3d.h);
export function label(text, at, { color, parent = scene } = {}) { const el = document.createElement('div'); el.textContent = text; if (color) { el.className = 'dot'; el.style.setProperty('--c', color); } names.append(el); const l = { el, at, parent, color(c) { if (this.c !== c) { this.c = c; el.style.setProperty('--c', c); } } }; marks.push(l); return l; }
export function wipe() { for (const [o, p] of stuff) { p.remove(o); o.traverse(x => { if (!x.isSprite) x.geometry?.dispose(); x.material?.dispose?.(); }); } stuff = []; view3d.globe = 0; mats.clear(); for (const l of marks) l.el.remove(); marks = []; }

/* ---------- launch vehicles, dimensions in metres from public figures ---------- */
const skin = c => new THREE.MeshStandardMaterial({ color: c, roughness: .55, metalness: .1 });
export function vehicle(name) {
  const white = skin('#e4e5e2'), grey = skin('#5d646c'), dark = skin('#24282d'), sand = skin('#a5744f'), all = new THREE.Group(), stages = [], turn = (pts, m) => new THREE.Mesh(new THREE.LatheGeometry(pts.map(p => new THREE.Vector2(...p)), 32), m);
  const tube = (r, y0, y1, m = white) => turn([[0, y0], [r, y0], [r, y1], [0, y1]], m), nozzle = (y, r) => turn([[r * .35, y], [r * .7, y - r * .9], [r, y - r * 2]], dark), nose = (r, y, h, m = white) => turn([[r, y], [r * .97, y + h * .25], [r * .8, y + h * .55], [r * .45, y + h * .85], [0, y + h]], m);
  dark.side = THREE.DoubleSide; const group = (...m) => { const g = new THREE.Group(); g.add(...m); all.add(g); return g; };
  let straps, fairing, height;
  if (name === 'LVM3') {
    height = 43.5; const pair = []; for (const s of [-1, 1]) { const g = new THREE.Group(); g.add(tube(1.6, 0, 21.5), tube(1.62, 4, 4.5, grey), tube(1.62, 12, 12.4, grey), nose(1.6, 21.5, 4), nozzle(0, 1.3)); g.position.x = s * 3.75; pair.push(g); } straps = group(...pair);
    stages.push({ g: group(tube(2, 2, 19.5), tube(2.02, 19.5, 22.5, grey), tube(2.02, 6, 6.4, grey), nozzle(2, .9)), y: 1, r: 1 }, { g: group(tube(2, 22.5, 31.5, sand), tube(2.02, 31.5, 32.5, grey), nozzle(22.5, .8)), y: 21, r: .8 }); fairing = group(turn([[2, 32.5], [2.5, 33.6], [2.5, 38.6]], white), nose(2.5, 38.6, 4.9)); all.add(Object.assign(tube(1.1, 32.5, 36, grey), { name: 'payload' }));
  } else {
    height = 44.4; const six = []; for (let i = 0; i < 6; i++) { const g = new THREE.Group(), a = i * Math.PI / 3 + .3; g.add(tube(.5, 0, 11), nose(.5, 11, 1.3), nozzle(0, .4)); g.position.set(Math.cos(a) * 1.95, 0, Math.sin(a) * 1.95); six.push(g); } straps = group(...six);
    stages.push({ g: group(tube(1.4, 0, 19), tube(1.42, 19, 20.5, grey), tube(1.42, 9, 9.3, grey), nozzle(0, 1.1)), y: -1, r: 1.1 }, { g: group(tube(1.4, 20.5, 31, sand), tube(1.42, 31, 32.2, grey), nozzle(20.5, .8)), y: 19.5, r: .8 }, { g: group(tube(1, 32.2, 35.2), nozzle(32.2, .5)), y: 31.5, r: .5 }, { g: group(tube(.9, 35.2, 37, grey), nozzle(35.2, .3)), y: 35, r: .3 }); fairing = group(turn([[1.4, 35.4], [1.6, 36], [1.6, 41]], white), nose(1.6, 41, 3.4)); all.add(Object.assign(tube(.7, 37, 39, sand), { name: 'payload' }));
  }
  const plume = new THREE.Mesh(new THREE.CylinderGeometry(.55, 1, 1, 32, 12, true).translate(0, -.5, 0), new THREE.ShaderMaterial({ transparent: true, depthWrite: false, side: THREE.DoubleSide, blending: THREE.AdditiveBlending, uniforms: { tint: { value: new THREE.Color() }, power: { value: 1 } },
    vertexShader: 'varying float y0;varying vec3 n0;varying vec3 e0;void main(){y0=-position.y;vec4 v=modelViewMatrix*vec4(position,1.);n0=normalize(normalMatrix*vec3(normal.x,0.,normal.z));e0=normalize(-v.xyz);gl_Position=projectionMatrix*v;}',
    fragmentShader: 'uniform vec3 tint;uniform float power;varying float y0;varying vec3 n0;varying vec3 e0;void main(){float f=pow(abs(dot(normalize(n0),normalize(e0))),1.6);float a=pow(1.-y0,2.2)*f*power;gl_FragColor=vec4(mix(tint,vec3(1.),pow(1.-y0,9.)*.8)*a,a);}' })); all.add(plume);
  const root = new THREE.Group(); root.add(all); add(root);
  return { root, set(stage, on, height2, open) {
    const boosted = stage < 0, k = Math.max(stage, 0), s = stages[k]; straps.visible = boosted; stages.forEach((x, i) => { x.g.visible = i >= k; }); fairing.visible = !open; const cryo = name === 'LVM3' && k === 1, wide = Math.min(1 + Math.max(height2, 0) / 45, 4) * (boosted ? (name === 'LVM3' ? 3.6 : 2.2) : s.r * 1.6), long = (boosted ? 34 : 16) * Math.min(1 + Math.max(height2, 0) / 120, 1.7);
    plume.visible = on; plume.position.y = boosted ? -2 : s.y - 1; plume.scale.set(wide, long, wide); plume.material.uniforms.tint.value.set(cryo ? '#6f8fd8' : '#ffb066'); plume.material.uniforms.power.value = cryo ? .35 : clamp(1.1 - height2 / 250, .45, 1);
    const base = boosted || !k ? 0 : s.y; all.position.y = -(base + height) / 2;
  }, place(p, dir, px) { root.position.copy(p); root.quaternion.setFromUnitVectors(new THREE.Vector3(0, 1, 0), dir.clone().normalize()); root.scale.setScalar(px * 2 * Math.tan(cam.fov * Math.PI / 360) / view3d.h * cam.position.distanceTo(p) / height); } };
}

/* ---------- output ---------- */
export function resize() { const w = stage.clientWidth, h = stage.clientHeight; if (!w || !h) return; view3d.w = w; view3d.h = h; gl.setPixelRatio(view3d.ratio); gl.setSize(w, h, false); cam.aspect = w / h; cam.updateProjectionMatrix(); for (const m of mats) m.resolution.set(w, h); for (const [o] of stuff) if (o.isSprite) resize1(o); view3d.dirty = true; }
new ResizeObserver(resize).observe(stage);
const w3 = new THREE.Vector3(), e3 = new THREE.Vector3();
export function render() {
  scene.updateMatrixWorld(); cam.updateMatrixWorld();
  const ball = earth.visible ? 1 : view3d.globe; for (const l of marks) { w3.copy(l.at); l.parent.localToWorld(w3); e3.copy(w3).sub(cam.position); const L = e3.length(), b = -cam.position.dot(e3) / L, miss = Math.sqrt(Math.max(cam.position.lengthSq() - b * b, 0)), hid = ball && miss < .995 * ball && b > 0 && b < L; w3.project(cam); const on = !l.off && !hid && w3.z < 1; if (l.on !== on) { l.on = on; l.el.style.display = on ? '' : 'none'; } if (on) l.el.style.transform = `translate(${((w3.x + 1) / 2 * view3d.w).toFixed(1)}px,${((1 - w3.y) / 2 * view3d.h - 9).toFixed(1)}px)`; }
  gl.render(scene, cam); view3d.dirty = false;
}
/** Lowers the resolution when frames come late, so that motion stays smooth on slow graphics. */
let slow = 0, count = 0; export function pace(dt) { if (dt > 100) return; count++; if (dt > 24) slow++; if (count >= 60) { if (slow > 24 && view3d.ratio > 1) { view3d.ratio = Math.max(1, view3d.ratio - .25); resize(); } count = slow = 0; } }
