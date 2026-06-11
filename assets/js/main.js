document.addEventListener('DOMContentLoaded', () => {
    const faders = document.querySelectorAll('.fade-in-section, .slide-up-section');
    
    const appearOptions = {
        threshold: 0.1,
        rootMargin: "0px 0px -50px 0px"
    };
    
    const appearOnScroll = new IntersectionObserver(function(entries, observer) {
        entries.forEach(entry => {
            if (!entry.isIntersecting) {
                return;
            } else {
                entry.target.classList.add('is-visible');
                observer.unobserve(entry.target);
            }
        });
    }, appearOptions);
    
    faders.forEach(fader => {
        appearOnScroll.observe(fader);
    });

    // Mobile menu toggle
    const menuButton = document.getElementById('mobile-menu-button');
    const mobileMenu = document.getElementById('mobile-menu');

    if (menuButton && mobileMenu) {
        const setMenuOpen = (open) => {
            mobileMenu.classList.toggle('hidden', !open);
            mobileMenu.classList.toggle('flex', open);
            menuButton.setAttribute('aria-expanded', String(open));
            menuButton.setAttribute('aria-label', open ? 'Close menu' : 'Open menu');
            menuButton.querySelector('span').textContent = open ? 'close' : 'menu';
        };

        menuButton.addEventListener('click', () => {
            setMenuOpen(mobileMenu.classList.contains('hidden'));
        });

        mobileMenu.querySelectorAll('a').forEach(link => {
            link.addEventListener('click', () => setMenuOpen(false));
        });
    }

    const prefersReducedMotion = window.matchMedia('(prefers-reduced-motion: reduce)').matches;

    // Typing-effect hero tagline
    const typedEl = document.getElementById('typed-text');
    if (typedEl && !prefersReducedMotion) {
        const phrases = [
            'A/B testing & experimentation',
            'predictive modeling',
            'analytics infrastructure',
            'AI agent workflows'
        ];
        let phraseIndex = 0;
        let charIndex = phrases[0].length; // HTML ships with the first phrase fully typed
        let deleting = true;

        const step = () => {
            const phrase = phrases[phraseIndex];
            charIndex += deleting ? -1 : 1;
            typedEl.textContent = phrase.slice(0, charIndex);

            let delay = deleting ? 35 : 70;
            if (!deleting && charIndex === phrase.length) {
                deleting = true;
                delay = 2400;
            } else if (deleting && charIndex === 0) {
                deleting = false;
                phraseIndex = (phraseIndex + 1) % phrases.length;
                delay = 500;
            }
            setTimeout(step, delay);
        };
        setTimeout(step, 2400);
    }

    // Constellation background
    const canvas = document.getElementById('constellation');
    if (canvas && !prefersReducedMotion) {
        const ctx = canvas.getContext('2d');
        const pointer = { x: null, y: null };
        const particles = [];
        const LINK_DIST = 120;
        const POINTER_DIST = 180;
        let width, height;

        const resize = () => {
            const dpr = window.devicePixelRatio || 1;
            width = window.innerWidth;
            height = window.innerHeight;
            canvas.width = width * dpr;
            canvas.height = height * dpr;
            canvas.style.width = width + 'px';
            canvas.style.height = height + 'px';
            ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

            const target = Math.min(110, Math.floor((width * height) / 18000));
            while (particles.length < target) {
                particles.push({
                    x: Math.random() * width,
                    y: Math.random() * height,
                    vx: (Math.random() - 0.5) * 0.4,
                    vy: (Math.random() - 0.5) * 0.4,
                    r: 1 + Math.random() * 1.5
                });
            }
            particles.length = target;
        };

        const tick = () => {
            ctx.clearRect(0, 0, width, height);

            for (const p of particles) {
                p.x += p.vx;
                p.y += p.vy;

                // Gentle drift toward the cursor so the interaction feels deliberate
                if (pointer.x !== null) {
                    const dx = pointer.x - p.x;
                    const dy = pointer.y - p.y;
                    const dist = Math.hypot(dx, dy);
                    if (dist < POINTER_DIST && dist > 40) {
                        const pull = 0.012 * (1 - dist / POINTER_DIST);
                        p.x += dx * pull;
                        p.y += dy * pull;
                    }
                }

                if (p.x < 0) p.x += width; else if (p.x > width) p.x -= width;
                if (p.y < 0) p.y += height; else if (p.y > height) p.y -= height;

                ctx.beginPath();
                ctx.arc(p.x, p.y, p.r, 0, Math.PI * 2);
                ctx.fillStyle = 'rgba(214, 228, 249, 0.5)';
                ctx.fill();
            }

            for (let i = 0; i < particles.length; i++) {
                const a = particles[i];
                for (let j = i + 1; j < particles.length; j++) {
                    const b = particles[j];
                    const dist = Math.hypot(a.x - b.x, a.y - b.y);
                    if (dist < LINK_DIST) {
                        // Quadratic falloff: links fade out smoothly instead of popping at the cutoff
                        const t = 1 - dist / LINK_DIST;
                        ctx.strokeStyle = 'rgba(0, 218, 243, ' + (0.16 * t * t).toFixed(3) + ')';
                        ctx.beginPath();
                        ctx.moveTo(a.x, a.y);
                        ctx.lineTo(b.x, b.y);
                        ctx.stroke();
                    }
                }
                if (pointer.x !== null) {
                    const dist = Math.hypot(a.x - pointer.x, a.y - pointer.y);
                    if (dist < POINTER_DIST) {
                        const t = 1 - dist / POINTER_DIST;
                        ctx.strokeStyle = 'rgba(0, 218, 243, ' + (0.35 * t * t).toFixed(3) + ')';
                        ctx.beginPath();
                        ctx.moveTo(a.x, a.y);
                        ctx.lineTo(pointer.x, pointer.y);
                        ctx.stroke();
                    }
                }
            }

            // Soft glow anchoring the cursor, so converging lines meet something visible
            if (pointer.x !== null) {
                const glow = ctx.createRadialGradient(pointer.x, pointer.y, 0, pointer.x, pointer.y, 70);
                glow.addColorStop(0, 'rgba(0, 218, 243, 0.22)');
                glow.addColorStop(1, 'rgba(0, 218, 243, 0)');
                ctx.fillStyle = glow;
                ctx.fillRect(pointer.x - 70, pointer.y - 70, 140, 140);

                ctx.beginPath();
                ctx.arc(pointer.x, pointer.y, 2.5, 0, Math.PI * 2);
                ctx.fillStyle = 'rgba(0, 218, 243, 0.9)';
                ctx.fill();
            }

            requestAnimationFrame(tick);
        };

        window.addEventListener('resize', resize);
        window.addEventListener('pointermove', e => {
            pointer.x = e.clientX;
            pointer.y = e.clientY;
        });
        document.documentElement.addEventListener('pointerleave', () => {
            pointer.x = null;
            pointer.y = null;
        });

        resize();
        requestAnimationFrame(tick);
    }
});
