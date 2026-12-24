(() => {
  const icons = {
    atom: "M20 12C20 14.4 16.4 16.3 12 16.3S4 14.4 4 12 7.6 7.7 12 7.7 20 9.6 20 12Z M16 18.9C13.9 20.1 10.4 17.9 8.3 14.1S5.9 6.2 8 5.1 13.6 6.1 15.7 9.9 18.1 17.8 16 18.9Z M8 18.9C5.9 17.8 6.2 13.7 8.3 9.9S13.9 3.9 16 5.1 17.8 10.3 15.7 14.1 10.1 20.1 8 18.9Z",
    search: "M16 10.5A5.5 5.5 0 1 1 5 10.5 5.5 5.5 0 0 1 16 10.5Z M14.6 14.6 20 20",
    spark: "M10 3Q11 11 18 12Q11 13 10 21Q9 13 2 12Q9 11 10 3Z M18 2V8 M15 5H21 M19 16V20 M17 18H21",
    longevity: "M12 21V11M12 16C4 16 3 11 3 7Q10 7 12 13M12 12C12 5 17 3 21 3C21 9 19 13 12 13M7 21H17",
    layers: "M3 8 12 3 21 8 12 13Z M3 12 12 17 21 12 M3 16 12 21 21 16",
    bolt: "M13 2.5 5 13H11L10.4 21.5 19 11H13.1Z",
    chip: "M7 5H17L19 7V17L17 19H7L5 17V7Z M9 9H15V15H9Z M9 2.5V5 M15 2.5V5 M9 19V21.5 M15 19V21.5 M2.5 9H5 M2.5 15H5 M19 9H21.5 M19 15H21.5",
    cluster: "M4 4H20V9H4Z M4 15H20V20H4Z M7 6.5H8 M7 17.5H8 M12 9V15 M10 12H14",
    folder: "M3 6H9L11 8H21V19H3Z M3 11H21",
    results: "M5 3H15L19 7V21H5Z M14 3V8H19 M9 17V14 M12 17V11 M15 17V13",
    movie: "M3 6H15V18H3Z M15 10L21 7V17L15 14 M7 10L11 12L7 14Z",
    pin: "M6 17L3 21L8 20L20 8L16 4L4 16L6 17 M13 7L17 11 M12 20H21",
    screen: "M6 5H3V9 M18 5H21V9 M6 19H3V15 M18 19H21V15 M6 12H9L11 8L13 16L15 12H18",
    refold: "M3 8Q8 2 12 12T21 16 M3 16Q8 22 12 12T21 8 M6 7V17 M18 7V17",
    human: "M15.5 6.5A3.5 3.5 0 1 1 8.5 6.5A3.5 3.5 0 1 1 15.5 6.5 M4 20C4 10 20 10 20 20 M9 17H15 M12 14V20",
    document: "M5 3H14L19 8V21H5Z M14 3V8H19 M9 12H15 M9 16H15",
    viewer: "M3 8V4H7 M17 4H21V8 M21 16V20H17 M7 20H3V16 M5 12Q12 3 19 12Q12 21 5 12Z M14 12A2 2 0 1 1 10 12A2 2 0 1 1 14 12",
    import: "M5 4H11 M5 4V20H19V14 M12 4V14 M8 10L12 14L16 10",
    keyboard: "M2 5H22V19H2Z M6 9H6.2 M10 9H10.2 M14 9H14.2 M18 9H18.2 M6 12H6.2 M10 12H10.2 M14 12H14.2 M18 12H18.2 M8 15H16",
    expand: "M5 10L12 3L19 10 M5 20L12 13L19 20",
    widen: "M9 5H3V11 M3 5L10 12 M15 19H21V13 M21 19L14 12",
    narrow: "M3 5L10 12 M4 12H10V6 M21 19L14 12 M20 12H14V18",
    refresh: "M20 10A8 8 0 0 0 6 6L4 9 M4 3V9H10 M4 14A8 8 0 0 0 18 18L20 15 M20 21V15H14",
    rail: "M3.5 5.5H20.5V18.5H3.5Z M9 5.5V18.5 M13 9H17 M13 13H17",
    close: "M6 6 18 18 M18 6 6 18",
    pause: "M8.5 5.5V18.5 M15.5 5.5V18.5",
    play: "M8 5 19 12 8 19Z",
    minus: "M5.5 12H18.5",
    plus: "M5.5 12H18.5 M12 5.5V18.5",
    reset: "M4 10A8.1 8.1 0 1 1 5.7 17.6 M4 4.5V10.5H10 M12 9V15 M9 12H15",
    grok: "M8 18.5C5.4 17.8 4 15.8 4 13.2 4 8.6 9.4 5 14.3 5.4 M16 6.3C18.2 7.4 19.6 9.2 19.6 11.5 19.6 15.5 16.2 18.3 12.5 18.9 M5 21 20 3",
    claude: "M12 3 11.7 9 M18.4 5.5 14.1 9.9 M21 12 15 11.8 M18.1 18.5 13.9 14.2 M12 21 12.2 15 M5.6 18.4 9.9 14 M3 12 9 12.2 M5.9 5.5 10.1 9.9 M11.7 9 15 11.8 12.2 15 9 12.2Z",
    openai: "M12 3.5 18 7V13.5L12 17 6 13.5V7Z M12 8 18 11.5V18L12 21.5 6 18V11.5Z M12 8V3.5 M12 17V21.5",
    nvidia: "M3.5 12 9 6H20.5V18H9Z M8 12 12 8.5H17.5V15.5H12Z M12.6 12H14.5",
    openrouter: "M3.5 12H9L15 6H20 M16.5 3 20 6 16.5 9 M9 12 15 18H20 M16.5 15 20 18 16.5 21",
  };

  const providerColors = {
    grok: "#dcecf1",
    claude: "#f0ab88",
    openai: "#a4e6d0",
    nvidia: "#b7df8a",
    openrouter: "#aabaff",
  };

  function drawIcon(canvas, name = canvas.dataset.icon) {
    const ratio = Math.min(devicePixelRatio, 2);
    canvas.width = canvas.height = 24 * ratio;
    const context = canvas.getContext("2d");
    context.scale(ratio, ratio);
    context.lineWidth = 1.6;
    context.lineCap = "round";
    context.lineJoin = "round";
    context.strokeStyle = canvas.matches("#expand-panel .icon, #ai-fit .icon") ? "cyan" : providerColors[name] || "#88e7db";
    context.stroke(new Path2D(icons[name]));
    if (name === "atom") {
      context.fillStyle = context.strokeStyle;
      context.beginPath();
      context.arc(12, 12, 1.6, 0, Math.PI * 2);
      context.fill();
    }
  }

  function prepareCanvas(canvas) {
    const width = canvas.clientWidth;
    const height = canvas.clientHeight;
    const ratio = Math.min(devicePixelRatio, 2);
    const pixelWidth = Math.round(width * ratio);
    const pixelHeight = Math.round(height * ratio);
    if (canvas.width !== pixelWidth || canvas.height !== pixelHeight) {
      canvas.width = pixelWidth;
      canvas.height = pixelHeight;
    }
    const context = canvas.getContext("2d");
    context.setTransform(ratio, 0, 0, ratio, 0, 0);
    context.clearRect(0, 0, width, height);
    return { context, width, height };
  }

  function drawStars(canvas) {
    const { context, width, height } = prepareCanvas(canvas);
    let seed = 13417;
    function random() {
      seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0;
      return seed / 4294967296;
    }

    const count = Math.ceil(width * height / 4700);
    for (let index = 0; index < count; index += 1) {
      const x = random() * width;
      const y = random() * height;
      const light = random();
      const bright = light > 0.965;
      const radius = bright ? 1.1 : 0.35 + 0.55 * light;
      const tint = index % 7 === 0 ? "226, 171, 117" : "153, 204, 228";
      if (bright) {
        const bloom = context.createRadialGradient(x, y, 0, x, y, 7);
        bloom.addColorStop(0, `rgba(${tint}, 0.3)`);
        bloom.addColorStop(1, `rgba(${tint}, 0)`);
        context.fillStyle = bloom;
        context.fillRect(x - 7, y - 7, 14, 14);
      }
      context.fillStyle = `rgba(${tint}, ${0.12 + 0.44 * light})`;
      context.beginPath();
      context.arc(x, y, radius, 0, Math.PI * 2);
      context.fill();
    }
  }

  function reticleRadius(width, height) {
    return 0.437 * Math.min(width, height);
  }

  function drawReticle(canvas) {
    const { context, width, height } = prepareCanvas(canvas);
    const radius = reticleRadius(width, height);
    if (radius < 10) return;
    const tau = Math.PI * 2;
    context.translate(width / 2, height / 2);
    context.lineWidth = 1;

    const glow = context.createRadialGradient(0, 0, radius * 0.14, 0, 0, radius * 1.16);
    glow.addColorStop(0, "rgba(45, 152, 147, 0.16)");
    glow.addColorStop(0.66, "rgba(24, 104, 111, 0.12)");
    glow.addColorStop(1, "rgba(24, 104, 111, 0)");
    context.fillStyle = glow;
    context.fillRect(-radius * 1.16, -radius * 1.16, radius * 2.32, radius * 2.32);

    context.strokeStyle = "#6bbdbb26";
    context.beginPath();
    context.moveTo(-radius * 1.11, 0);
    context.lineTo(radius * 1.11, 0);
    context.moveTo(0, -radius * 1.11);
    context.lineTo(0, radius * 1.11);
    context.stroke();

    context.beginPath();
    context.arc(0, 0, radius, 0, tau);
    context.strokeStyle = "#77d1d153";
    context.stroke();
    context.beginPath();
    context.arc(0, 0, radius * 0.79, 0, tau);
    context.strokeStyle = "#77d1d131";
    context.setLineDash([2, 6]);
    context.stroke();
    context.setLineDash([]);

    for (let index = 0; index < 72; index += 1) {
      const angle = index * tau / 72;
      const major = index % 6 === 0;
      const cardinal = index % 18 === 0;
      const inner = radius * (cardinal ? 0.916 : major ? 0.953 : 0.978);
      const outer = radius * (cardinal ? 1.028 : 1);
      context.beginPath();
      context.moveTo(inner * Math.cos(angle), inner * Math.sin(angle));
      context.lineTo(outer * Math.cos(angle), outer * Math.sin(angle));
      context.strokeStyle = cardinal ? "#eeb976a6" : major ? "#7fdbd5a3" : "#77d1d150";
      context.stroke();
    }

    for (const quadrant of [0, 1, 2, 3]) {
      const start = quadrant * tau / 4 + 0.22;
      context.beginPath();
      context.arc(0, 0, radius * 1.045, start, start + 0.44);
      context.strokeStyle = "#72d0d152";
      context.stroke();
      const x = (quadrant === 0 || quadrant === 3 ? 1 : -1) * radius * 0.92;
      const y = (quadrant < 2 ? 1 : -1) * radius * 0.92;
      const length = Math.min(radius * 0.085, 18);
      context.beginPath();
      context.moveTo(x - Math.sign(x) * length, y);
      context.lineTo(x, y);
      context.lineTo(x, y - Math.sign(y) * length);
      context.strokeStyle = "#72d0d15e";
      context.stroke();
    }
  }
  // The three buttons share a grid cell with the compass. Keep their
  // centres at the projected tips whenever possible. In a shallow dock
  // there is only one row of room, even when two axes point straight up.
  function placeAxes(context, vectors, buttons, width, height) {
    const diameter = buttons[0].offsetWidth;
    const gap = diameter + 2;
    const rx = (width-diameter)/2-1, ry = (height-diameter)/2-1;
    // Stop the shaft inside the visible disc, including when a generous
    // transparent touch border separates the letter from the dial edge.
    const arm = Math.min(rx,height/2-diameter/4);
    for (const [index,v] of vectors.entries()) {
      v.button = buttons[index];
      v.tipX = arm*v.point[0];
      v.tipY = -arm*v.point[1];
      v.x = rx*v.point[0];
      v.y = -ry*v.point[1];
    }
    const pairs = [[0,1],[1,2],[2,0]];
    // The visible discs sit inside square hit areas. Separate along the
    // nearer free direction so diagonal neighbors do not steal corner taps.
    for (let pass=0;pass<8 && 2*ry>=gap;pass++) {
      let clear = true;
      for (const [i,j] of pairs) {
        const a = vectors[i], b = vectors[j];
        const dx = a.x-b.x, dy = a.y-b.y;
        if (Math.max(Math.abs(dx),Math.abs(dy))>=gap-.01) continue;
        clear = false;
        const alongX = 2*rx>=gap && Math.abs(dx)>=Math.abs(dy);
        const key = alongX ? "x" : "y", limit = (alongX ? rx : ry)-gap/2;
        const middle = Math.max(-limit,Math.min(limit,(a[key]+b[key])/2));
        const half = a[key]<b[key] ? -gap/2 : gap/2;
        a[key] = middle+half;
        b[key] = middle-half;
      }
      if (clear) break;
    }
    if (pairs.some(([i,j])=>Math.max(Math.abs(vectors[i].x-vectors[j].x),Math.abs(vectors[i].y-vectors[j].y))<diameter+1)) {
      if (rx>=gap) {
        vectors.sort((a,b)=>a.point[0]-b.point[0]);
        vectors.forEach((v,i)=>{ v.x = (i-1)*rx; });
      } else {
        // A pinned landscape panel leaves a square slot. Choose the
        // nearest three distinct corners without shrinking the targets.
        const corners = [[-rx,-ry],[rx,-ry],[-rx,ry],[rx,ry]];
        const cost = vectors.map(v=>corners.map(([x,y])=>(x-rx*v.point[0])**2+(y+ry*v.point[1])**2));
        let best = Infinity, layout;
        for (let i=0;i<4;i++) for (let j=0;j<4;j++) for (let k=0;k<4;k++) {
          if (i===j || j===k || i===k) continue;
          const score = cost[0][i]+cost[1][j]+cost[2][k];
          if (score<best) { best=score; layout=[i,j,k]; }
        }
        vectors.forEach((v,i)=>{ [v.x,v.y] = corners[layout[i]]; });
      }
    }
    context.translate(width/2,height/2);
    context.lineCap = "round";
    for (const v of vectors) {
      v.button.style.translate = v.x.toFixed(2)+"px "+v.y.toFixed(2)+"px";
      context.strokeStyle = v.color;
      context.lineWidth = 2+v.point[2]*.55;
      context.beginPath();
      context.moveTo(0,0);
      context.lineTo(v.tipX,v.tipY);
      context.lineTo(v.x,v.y);
      context.stroke();
    }
    context.fillStyle = "#e4f9ff";
    context.beginPath();
    context.arc(0,0,2.5,0,Math.PI*2);
    context.fill();
  }
  // The original launcher loads this compass even when the optional
  // structure tools are unavailable. Face each axis without changing roll
  // between taps. Both signs of a quaternion describe the same pose.
  const half = Math.SQRT1_2;
  const axisPoses = {
    X:[[0,-half,0,half],[0,half,0,half]],
    Y:[[half,0,0,half],[-half,0,0,half]],
    Z:[[0,0,0,1],[0,1,0,0]],
  };
  function axisView(axis,rotation) {
    const [front,back] = axisPoses[axis];
    const aligned = pose=>Math.abs(pose.reduce((n,c,i)=>n+c*rotation[i],0))>1-1e-8;
    const reverse = aligned(front);
    return {pose:reverse ? back : front, reverse, current:reverse || aligned(back)};
  }

  function drawAxes(canvas, [x, y, z, w], buttons) {
    const { context, width, height } = prepareCanvas(canvas);
    const size = Math.min(width, height);
    if (size < 24) return;
    const radius = Math.min(7.6, Math.max(5.4, size * .125));
    const limit = size / 2 - radius - 1.5;
    const vectors = [
      { label: "X", color: "#ff867c", point: [1 - 2 * (y * y + z * z), 2 * (x * y + w * z), 2 * (x * z - w * y)] },
      { label: "Y", color: "#70ebaf", point: [2 * (x * y - w * z), 1 - 2 * (x * x + z * z), 2 * (y * z + w * x)] },
      { label: "Z", color: "#7dbbff", point: [2 * (x * z + w * y), 2 * (y * z - w * x), 1 - 2 * (x * x + y * y)] },
    ];
    if (buttons?.length===3) return placeAxes(context,vectors,buttons,width,height);
    // Keep the actual projected directions. If two tips overlap, move
    // only their letter badges, never the underlying axes.
    for (const v of vectors) {
      v.x = v.tipX = limit * v.point[0];
      v.y = v.tipY = -limit * v.point[1];
    }
    const clamp = n => Math.max(-limit, Math.min(limit, n));
    const gap = 2 * radius + 1.5;
    for (let pass = 0; pass < 7; pass++) {
      let clear = true;
      for (let i = 0; i < 2; i++) for (let j = i + 1; j < 3; j++) {
        const a = vectors[i], b = vectors[j];
        let dx = a.x - b.x, dy = a.y - b.y;
        const length = Math.hypot(dx, dy);
        if (length >= gap - .01) continue;
        clear = false;
        if (length < .01) { dx = -a.y; dy = a.x; }
        const shift = (gap - length) / (2 * Math.hypot(dx, dy) || 1);
        a.x = clamp(a.x + shift * dx);
        a.y = clamp(a.y + shift * dy);
        b.x = clamp(b.x - shift * dx);
        b.y = clamp(b.y - shift * dy);
      }
      if (clear) break;
    }
    vectors.sort((a, b) => a.point[2] - b.point[2]);
    context.translate(width / 2, height / 2);
    context.lineCap = "round";
    for (const v of vectors) {
      context.strokeStyle = v.color;
      context.lineWidth = 1.8;
      context.beginPath();
      context.moveTo(0, 0);
      context.lineTo(v.tipX, v.tipY);
      context.lineTo(v.x, v.y);
      context.stroke();
    }
    context.fillStyle = "#e4f9ff";
    context.beginPath();
    context.arc(0, 0, 2, 0, Math.PI * 2);
    context.fill();
    context.font = `bold ${size < 50 ? 9 : 11}px "IBM Plex Mono", monospace`;
    context.textAlign = "center";
    context.textBaseline = "middle";
    for (const { label, x, y, point, color } of vectors) {
      const depth = point[2];
      context.beginPath();
      context.arc(x, y, radius * (.93 + .07 * depth), 0, Math.PI * 2);
      context.fillStyle = "#071522";
      context.fill();
      context.strokeStyle = color;
      context.lineWidth = 1.3 + .5 * depth;
      context.stroke();
      context.fillStyle = color;
      context.fillText(label, x, y);
    }
  }

  for (const canvas of document.querySelectorAll("canvas[data-icon]")) drawIcon(canvas);
  const stars = document.getElementById("stars");
  const reticle = document.getElementById("reticle");
  const artSize = new ResizeObserver((entries) => {
    for (const { target } of entries) {
      if (target === stars) drawStars(stars);
      else drawReticle(reticle);
    }
  });
  artSize.observe(stars);
  artSize.observe(reticle);
  window.previewArt = { drawIcon, drawAxes, axisView, reticleRadius };
})();
