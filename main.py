import numpy as np
import pygame 

CELL_SIZE = 12
SPEED = 10
FPS = 60
RANDOM_DENSITY = 0.2525

def empty_board(rows, cols):
    return np.zeros((rows, cols), dtype=np.uint8)


def random_board(rows, cols):
    return (np.random.random((rows, cols)) < RANDOM_DENSITY).astype(np.uint8)


def count_neighbors(board):
    """
    Cuenta los vecinos vivos de cada célula usando np.roll para desplazar la matriz,
    de esta forma: np.roll(tablero a mover, desplazamiento, 0 para Y o 1 para X).
    """
    neighbors = empty_board(*board.shape)

    for dy in [-1, 0, 1]:
        for dx in [-1, 0, 1]:
            if dy != 0 or dx != 0:
                neighbors += np.roll(np.roll(board, dy, axis=0), dx, axis=1)
    return neighbors


def next_generation(board):
    neighbors = count_neighbors(board)
    # Se convierte a booleano para que ~ sea una negación lógica y no bit a bit.
    # Con NumPy se opera todo de golpe: True es una célula viva y False una muerta.
    alive = board.astype(bool)
    survives = alive & ((neighbors == 2) | (neighbors == 3))
    born = ~alive & (neighbors == 3)
    return (survives | born).astype(np.uint8)


def resize_board(board, new_rows, new_cols):
    new_board = empty_board(new_rows, new_cols)
    rows, cols = min(new_rows, board.shape[0]), min(new_cols, board.shape[1])
    new_board[:rows, :cols] = board[:rows, :cols]
    return new_board


def compute_layout(window_size):
    width, height = window_size
    cols, rows = width // CELL_SIZE, height // CELL_SIZE
    offset_x = (width - (cols * CELL_SIZE)) // 2
    offset_y = (height - (rows * CELL_SIZE)) // 2
    return rows, cols, (offset_x, offset_y)


def draw_point(event, board, offset, rows, cols):
    x, y = event.pos
    col, row = (x - offset[0]) // CELL_SIZE, (y - offset[1]) // CELL_SIZE
    if 0 <= row < rows and 0 <= col < cols:  # Verifica que el clic haya sido en el tablero.
        board[row, col] ^= 1  # Invierte la célula: 1 pasa a 0 y 0 pasa a 1.


def create_window():
    return pygame.Window(title="Game of Life", size=pygame.display.get_desktop_sizes()[0], resizable=True)


def draw_board(screen, board, offset):
    screen.fill(0)  # (0,0,0) es negro.
    # Surfarray espera una matriz [x, y] y se tiene [y, x], por lo que se usa la transpuesta.
    gray = (board.T * 255).astype(int)
    # Se crea una superficie pequeña de 1 px por célula que luego se escala,
    # eso mejora el rendimiento en vez de dibujar cada célula una por una.
    small = pygame.surfarray.make_surface(gray)
    rows, cols = board.shape
    big = pygame.transform.scale(small, (cols * CELL_SIZE, rows * CELL_SIZE))
    screen.blit(big, offset)


class Game:

    def __init__(self):
        pygame.init()
        self.window = create_window()
        self.clock = pygame.time.Clock()
        self.window_size = self.window.get_surface().get_size()
        self.rows, self.cols, self.offset = compute_layout(self.window_size)
        self.board = empty_board(self.rows, self.cols)
        self.paused = True
        self.generation = 0
        self.elapsed_ms = 0
        self.running = True

    def check_resize(self, screen):
        if screen.get_size() != self.window_size:
            self.window_size = screen.get_size()
            self.rows, self.cols, self.offset = compute_layout(self.window_size)
            self.board = resize_board(self.board, self.rows, self.cols)

    def handle_events(self):
        for event in pygame.event.get():
            if event.type == pygame.QUIT:
                self.running = False
            elif event.type == pygame.KEYDOWN:
                if event.key == pygame.K_SPACE:
                    self.paused, self.elapsed_ms = not self.paused, 0
                elif event.key == pygame.K_r and self.paused:
                    self.board, self.generation = random_board(self.rows, self.cols), 0
                elif event.key == pygame.K_e and self.paused:
                    self.board, self.generation = empty_board(self.rows, self.cols), 0
            elif event.type == pygame.MOUSEBUTTONDOWN and event.button == 1 and self.paused:
                draw_point(event, self.board, self.offset, self.rows, self.cols)

    def update(self, dt):
        if self.paused:
            return

        # Si un frame tarda mucho, se calculan varias generaciones para no perder el ritmo.
        self.elapsed_ms += dt
        interval = 1000 / SPEED
        while self.elapsed_ms >= interval:
            self.board = next_generation(self.board)
            self.generation += 1
            self.elapsed_ms -= interval

    def draw(self, screen):
        draw_board(screen, self.board, self.offset)
        self.window.flip()

    def run(self):
        while self.running:
            dt = self.clock.tick(FPS)
            screen = self.window.get_surface()
            self.check_resize(screen)
            self.handle_events()
            self.update(dt)
            self.draw(screen)

        pygame.quit()


if __name__ == "__main__":
    Game().run()
