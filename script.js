// ===== Nav scroll effect =====
const nav = document.getElementById('nav');
window.addEventListener('scroll', () => {
  nav.classList.toggle('scrolled', window.scrollY > 20);
});

// ===== Mobile nav toggle =====
const navToggle = document.getElementById('navToggle');
const navLinks = document.querySelector('.nav-links');

navToggle.addEventListener('click', () => {
  navLinks.classList.toggle('open');
});

navLinks.addEventListener('click', (e) => {
  if (e.target.tagName === 'A') {
    navLinks.classList.remove('open');
  }
});

// ===== Smooth scroll for anchor links =====
document.querySelectorAll('a[href^="#"]').forEach(link => {
  link.addEventListener('click', (e) => {
    const target = document.querySelector(link.getAttribute('href'));
    if (target) {
      e.preventDefault();
      target.scrollIntoView({ behavior: 'smooth', block: 'start' });
    }
  });
});

// ===== Intersection Observer reveal =====
const revealEls = document.querySelectorAll(
  '.skill-card, .project-card, .contact-card, .about-grid, .stat, .badge'
);

revealEls.forEach((el, i) => {
  el.classList.add('reveal');
  if (i % 4 === 1) el.classList.add('reveal-delay-1');
  if (i % 4 === 2) el.classList.add('reveal-delay-2');
  if (i % 4 === 3) el.classList.add('reveal-delay-3');
});

const observer = new IntersectionObserver(
  (entries) => {
    entries.forEach(entry => {
      if (entry.isIntersecting) {
        entry.target.classList.add('visible');
        observer.unobserve(entry.target);
      }
    });
  },
  { threshold: 0.1, rootMargin: '0px 0px -40px 0px' }
);

revealEls.forEach(el => observer.observe(el));

// ===== DNA helix canvas animation =====
const canvas = document.getElementById('dnaCanvas');
const ctx = canvas.getContext('2d');

let width, height, animFrame;

function resize() {
  width = canvas.width = canvas.offsetWidth;
  height = canvas.height = canvas.offsetHeight;
}

resize();
window.addEventListener('resize', resize);

const particles = [];
const STRAND_COUNT = 2;
const POINTS_PER_STRAND = 60;
const AMPLITUDE = 80;

function lerp(a, b, t) {
  return a + (b - a) * t;
}

function draw(ts) {
  ctx.clearRect(0, 0, width, height);

  const t = ts * 0.0006;

  for (let s = 0; s < STRAND_COUNT; s++) {
    const offset = s * Math.PI;
    ctx.beginPath();

    for (let i = 0; i <= POINTS_PER_STRAND; i++) {
      const progress = i / POINTS_PER_STRAND;
      const x = progress * width;
      const y = height / 2 + Math.sin(progress * Math.PI * 4 + t + offset) * AMPLITUDE;

      if (i === 0) ctx.moveTo(x, y);
      else ctx.lineTo(x, y);
    }

    ctx.strokeStyle = s === 0
      ? 'rgba(88, 166, 255, 0.15)'
      : 'rgba(63, 185, 80, 0.12)';
    ctx.lineWidth = 2;
    ctx.stroke();
  }

  // Cross-links between strands
  for (let i = 0; i <= POINTS_PER_STRAND; i += 5) {
    const progress = i / POINTS_PER_STRAND;
    const x = progress * width;
    const y1 = height / 2 + Math.sin(progress * Math.PI * 4 + t) * AMPLITUDE;
    const y2 = height / 2 + Math.sin(progress * Math.PI * 4 + t + Math.PI) * AMPLITUDE;

    ctx.beginPath();
    ctx.moveTo(x, y1);
    ctx.lineTo(x, y2);
    ctx.strokeStyle = 'rgba(88, 166, 255, 0.06)';
    ctx.lineWidth = 1;
    ctx.stroke();

    // Nodes
    [y1, y2].forEach((y, idx) => {
      ctx.beginPath();
      ctx.arc(x, y, 3, 0, Math.PI * 2);
      ctx.fillStyle = idx === 0
        ? 'rgba(88, 166, 255, 0.3)'
        : 'rgba(63, 185, 80, 0.3)';
      ctx.fill();
    });
  }

  animFrame = requestAnimationFrame(draw);
}

animFrame = requestAnimationFrame(draw);
