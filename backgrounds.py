"""
Background generators for the futuristic UI of the Protein Structure Analyzer.
"""

def get_futuristic_background():
    """
    Returns an SVG-based futuristic background with animated elements.
    """
    background_svg = """
    <svg width="100%" height="100%" viewBox="0 0 1200 800" preserveAspectRatio="none" 
         xmlns="http://www.w3.org/2000/svg" 
         style="position: fixed; top: 0; left: 0; z-index: -1; opacity: 0.1;">
        
        <defs>
            <radialGradient id="grid-gradient" cx="50%" cy="50%" r="50%" fx="50%" fy="50%">
                <stop offset="0%" stop-color="#00BFFF" stop-opacity="0.3"/>
                <stop offset="100%" stop-color="#00BFFF" stop-opacity="0"/>
            </radialGradient>
            
            <filter id="glow" x="-20%" y="-20%" width="140%" height="140%">
                <feGaussianBlur stdDeviation="5" result="blur"/>
                <feComposite in="SourceGraphic" in2="blur" operator="over"/>
            </filter>
            
            <pattern id="smallGrid" width="40" height="40" patternUnits="userSpaceOnUse">
                <path d="M 40 0 L 0 0 0 40" fill="none" stroke="rgba(0, 191, 255, 0.1)" stroke-width="0.5"/>
            </pattern>
            
            <pattern id="grid" width="200" height="200" patternUnits="userSpaceOnUse">
                <rect width="200" height="200" fill="url(#smallGrid)"/>
                <path d="M 200 0 L 0 0 0 200" fill="none" stroke="rgba(0, 191, 255, 0.15)" stroke-width="1"/>
            </pattern>
            
            <linearGradient id="fadeGradient" x1="0%" y1="0%" x2="100%" y2="100%">
                <stop offset="0%" stop-color="#121725" stop-opacity="1"/>
                <stop offset="100%" stop-color="#0E1117" stop-opacity="1"/>
            </linearGradient>
        </defs>
        
        <!-- Background rectangle -->
        <rect width="100%" height="100%" fill="url(#fadeGradient)"/>
        
        <!-- Grid overlay -->
        <rect width="100%" height="100%" fill="url(#grid)"/>
        
        <!-- Centered glow -->
        <circle cx="50%" cy="50%" r="300" fill="url(#grid-gradient)" filter="url(#glow)">
            <animate attributeName="opacity" values="0.1;0.2;0.1" dur="10s" repeatCount="indefinite"/>
        </circle>
        
        <!-- Animated lines across the screen -->
        <g stroke="#00BFFF" stroke-width="0.5" opacity="0.3">
            <!-- Horizontal lines -->
            <line x1="0" y1="20%" x2="100%" y2="20%">
                <animate attributeName="y1" values="20%;60%;20%" dur="20s" repeatCount="indefinite"/>
                <animate attributeName="y2" values="20%;60%;20%" dur="20s" repeatCount="indefinite"/>
                <animate attributeName="opacity" values="0.3;0.1;0.3" dur="20s" repeatCount="indefinite"/>
            </line>
            
            <line x1="0" y1="80%" x2="100%" y2="80%">
                <animate attributeName="y1" values="80%;40%;80%" dur="25s" repeatCount="indefinite"/>
                <animate attributeName="y2" values="80%;40%;80%" dur="25s" repeatCount="indefinite"/>
                <animate attributeName="opacity" values="0.3;0.1;0.3" dur="25s" repeatCount="indefinite"/>
            </line>
            
            <!-- Vertical lines -->
            <line x1="30%" y1="0" x2="30%" y2="100%">
                <animate attributeName="x1" values="30%;70%;30%" dur="30s" repeatCount="indefinite"/>
                <animate attributeName="x2" values="30%;70%;30%" dur="30s" repeatCount="indefinite"/>
                <animate attributeName="opacity" values="0.3;0.1;0.3" dur="30s" repeatCount="indefinite"/>
            </line>
            
            <line x1="70%" y1="0" x2="70%" y2="100%">
                <animate attributeName="x1" values="70%;30%;70%" dur="28s" repeatCount="indefinite"/>
                <animate attributeName="x2" values="70%;30%;70%" dur="28s" repeatCount="indefinite"/>
                <animate attributeName="opacity" values="0.3;0.1;0.3" dur="28s" repeatCount="indefinite"/>
            </line>
        </g>
        
        <!-- Particles -->
        <g filter="url(#glow)">
            <!-- Top left particle -->
            <circle cx="10%" cy="10%" r="2" fill="#00FFFF">
                <animate attributeName="cx" values="10%;30%;10%" dur="15s" repeatCount="indefinite"/>
                <animate attributeName="cy" values="10%;40%;10%" dur="15s" repeatCount="indefinite"/>
                <animate attributeName="opacity" values="0.8;0.2;0.8" dur="15s" repeatCount="indefinite"/>
            </circle>
            
            <!-- Top right particle -->
            <circle cx="90%" cy="10%" r="2" fill="#00FFFF">
                <animate attributeName="cx" values="90%;70%;90%" dur="18s" repeatCount="indefinite"/>
                <animate attributeName="cy" values="10%;50%;10%" dur="18s" repeatCount="indefinite"/>
                <animate attributeName="opacity" values="0.8;0.2;0.8" dur="18s" repeatCount="indefinite"/>
            </circle>
            
            <!-- Bottom left particle -->
            <circle cx="10%" cy="90%" r="2" fill="#00FFFF">
                <animate attributeName="cx" values="10%;40%;10%" dur="20s" repeatCount="indefinite"/>
                <animate attributeName="cy" values="90%;60%;90%" dur="20s" repeatCount="indefinite"/>
                <animate attributeName="opacity" values="0.8;0.2;0.8" dur="20s" repeatCount="indefinite"/>
            </circle>
            
            <!-- Bottom right particle -->
            <circle cx="90%" cy="90%" r="2" fill="#00FFFF">
                <animate attributeName="cx" values="90%;60%;90%" dur="22s" repeatCount="indefinite"/>
                <animate attributeName="cy" values="90%;70%;90%" dur="22s" repeatCount="indefinite"/>
                <animate attributeName="opacity" values="0.8;0.2;0.8" dur="22s" repeatCount="indefinite"/>
            </circle>
        </g>
        
        <!-- DNA helix trace (symbolic) -->
        <g transform="translate(1000, 400)" stroke="#00BFFF" fill="none" opacity="0.2">
            <path d="M0,-100 C 20,-60 -20,60 0,100" stroke-width="1">
                <animate attributeName="d" values="M0,-100 C 20,-60 -20,60 0,100;M0,-100 C 40,-60 -40,60 0,100;M0,-100 C 20,-60 -20,60 0,100" dur="10s" repeatCount="indefinite"/>
            </path>
            <path d="M0,-100 C -20,-60 20,60 0,100" stroke-width="1">
                <animate attributeName="d" values="M0,-100 C -20,-60 20,60 0,100;M0,-100 C -40,-60 40,60 0,100;M0,-100 C -20,-60 20,60 0,100" dur="10s" repeatCount="indefinite"/>
            </path>
        </g>
        
        <!-- Molecular structure (simplified) at the bottom left -->
        <g transform="translate(200, 600)" stroke="#00BFFF" fill="none" opacity="0.2">
            <circle cx="0" cy="0" r="15" stroke-width="1"/>
            <circle cx="40" cy="-20" r="10" stroke-width="1"/>
            <circle cx="50" cy="30" r="12" stroke-width="1"/>
            <circle cx="-30" cy="30" r="8" stroke-width="1"/>
            <circle cx="-40" cy="-20" r="10" stroke-width="1"/>
            
            <line x1="0" y1="0" x2="40" y2="-20" stroke-width="1"/>
            <line x1="0" y1="0" x2="50" y2="30" stroke-width="1"/>
            <line x1="0" y1="0" x2="-30" y2="30" stroke-width="1"/>
            <line x1="0" y1="0" x2="-40" y2="-20" stroke-width="1"/>
            
            <animateTransform attributeName="transform" type="rotate" from="0 0 0" to="360 0 0" dur="100s" repeatCount="indefinite"/>
        </g>
    </svg>
    """
    return background_svg


def get_header_decoration():
    """
    Returns an SVG decoration for the header area.
    """
    header_svg = """
    <svg width="100%" height="80" viewBox="0 0 1200 80" preserveAspectRatio="none" 
         xmlns="http://www.w3.org/2000/svg" 
         style="position: absolute; top: 0; left: 0; z-index: -1;">
        
        <defs>
            <linearGradient id="headerGradient" x1="0%" y1="0%" x2="100%" y2="0%">
                <stop offset="0%" stop-color="#00BFFF" stop-opacity="0"/>
                <stop offset="50%" stop-color="#00BFFF" stop-opacity="0.2"/>
                <stop offset="100%" stop-color="#00BFFF" stop-opacity="0"/>
            </linearGradient>
        </defs>
        
        <!-- Header background highlight -->
        <rect x="0" y="0" width="100%" height="80" fill="url(#headerGradient)" opacity="0.5"/>
        
        <!-- Decorative line -->
        <line x1="0" y1="78" x2="100%" y2="78" stroke="#00BFFF" stroke-width="2" opacity="0.4"/>
        
        <!-- Animated accent points -->
        <circle cx="20%" cy="78" r="2" fill="#00FFFF" opacity="0.8">
            <animate attributeName="opacity" values="0.8;0.2;0.8" dur="3s" repeatCount="indefinite"/>
        </circle>
        
        <circle cx="40%" cy="78" r="2" fill="#00FFFF" opacity="0.8">
            <animate attributeName="opacity" values="0.8;0.2;0.8" dur="4s" repeatCount="indefinite"/>
        </circle>
        
        <circle cx="60%" cy="78" r="2" fill="#00FFFF" opacity="0.8">
            <animate attributeName="opacity" values="0.8;0.2;0.8" dur="3.5s" repeatCount="indefinite"/>
        </circle>
        
        <circle cx="80%" cy="78" r="2" fill="#00FFFF" opacity="0.8">
            <animate attributeName="opacity" values="0.8;0.2;0.8" dur="4.5s" repeatCount="indefinite"/>
        </circle>
    </svg>
    """
    return header_svg


def get_tab_decoration():
    """
    Returns an SVG decoration for the tabs area.
    """
    tabs_svg = """
    <svg width="100%" height="40" viewBox="0 0 1200 40" preserveAspectRatio="none" 
         xmlns="http://www.w3.org/2000/svg" 
         style="position: absolute; top: 0; left: 0; z-index: -1;">
        
        <defs>
            <linearGradient id="tabsGradient" x1="0%" y1="0%" x2="0%" y2="100%">
                <stop offset="0%" stop-color="#00BFFF" stop-opacity="0.1"/>
                <stop offset="100%" stop-color="#00BFFF" stop-opacity="0"/>
            </linearGradient>
        </defs>
        
        <!-- Tabs area highlight -->
        <rect x="0" y="0" width="100%" height="40" fill="url(#tabsGradient)"/>
        
        <!-- Accent line -->
        <line x1="0" y1="39" x2="100%" y2="39" stroke="#00BFFF" stroke-width="1" opacity="0.2"/>
    </svg>
    """
    return tabs_svg


def get_futuristic_logo():
    """
    Returns an SVG logo for the application.
    """
    logo_svg = """
    <svg width="80" height="80" viewBox="0 0 80 80" xmlns="http://www.w3.org/2000/svg">
        <defs>
            <radialGradient id="logoGlow" cx="50%" cy="50%" r="50%" fx="50%" fy="50%">
                <stop offset="0%" stop-color="#00FFFF" stop-opacity="0.8"/>
                <stop offset="100%" stop-color="#00BFFF" stop-opacity="0.2"/>
            </radialGradient>
            
            <filter id="logoFilter" x="-20%" y="-20%" width="140%" height="140%">
                <feGaussianBlur stdDeviation="2" result="blur"/>
                <feComposite in="SourceGraphic" in2="blur" operator="over"/>
            </filter>
        </defs>
        
        <!-- Background glow -->
        <circle cx="40" cy="40" r="35" fill="url(#logoGlow)" opacity="0.5" filter="url(#logoFilter)">
            <animate attributeName="opacity" values="0.5;0.7;0.5" dur="3s" repeatCount="indefinite"/>
        </circle>
        
        <!-- DNA helix representation -->
        <path d="M40,10 C 50,20 30,40 40,50 C 50,60 30,80 40,90" stroke="#00FFFF" stroke-width="2" fill="none" filter="url(#logoFilter)">
            <animate attributeName="stroke-dashoffset" from="100" to="0" dur="5s" repeatCount="indefinite"/>
        </path>
        
        <path d="M40,10 C 30,20 50,40 40,50 C 30,60 50,80 40,90" stroke="#40E0D0" stroke-width="2" fill="none" filter="url(#logoFilter)">
            <animate attributeName="stroke-dashoffset" from="0" to="100" dur="5s" repeatCount="indefinite"/>
        </path>
        
        <!-- Central protein structure symbol -->
        <circle cx="40" cy="40" r="10" fill="#00BFFF" opacity="0.7" filter="url(#logoFilter)">
            <animate attributeName="r" values="10;11;10" dur="3s" repeatCount="indefinite"/>
        </circle>
        
        <!-- Orbiting molecules -->
        <g filter="url(#logoFilter)">
            <circle cx="40" cy="20" r="3" fill="#00FFFF">
                <animateTransform attributeName="transform" type="rotate" from="0 40 40" to="360 40 40" dur="10s" repeatCount="indefinite"/>
            </circle>
            
            <circle cx="60" cy="40" r="3" fill="#40E0D0">
                <animateTransform attributeName="transform" type="rotate" from="90 40 40" to="450 40 40" dur="8s" repeatCount="indefinite"/>
            </circle>
            
            <circle cx="40" cy="60" r="3" fill="#00FFFF">
                <animateTransform attributeName="transform" type="rotate" from="180 40 40" to="540 40 40" dur="12s" repeatCount="indefinite"/>
            </circle>
            
            <circle cx="20" cy="40" r="3" fill="#40E0D0">
                <animateTransform attributeName="transform" type="rotate" from="270 40 40" to="630 40 40" dur="9s" repeatCount="indefinite"/>
            </circle>
        </g>
    </svg>
    """
    return logo_svg