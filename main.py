import numpy as np
import pygame

CELL_SIZE = 12
SPEED = 10  # Initial speed, in generations per second.
SPEEDS = (1, 2, 5, 10, 20, 30, 60)  # Speeds available with the up and down arrows.
FPS = 60
MAX_FRAME_MS = 250  # Longest frame that is caught up on, so a freeze does not cause a burst.
RANDOM_DENSITY = 0.25

# Placed with the keys 1 to 5, in this order.
PATTERNS = {
    "glider": [".O.", "..O", "OOO"],
    "lwss": [".O..O", "O....", "O...O", "OOOO."],
    "rpent": [".OO", "OO.", ".O."],
    "acorn": [".O.....", "...O...", "OO..OOO"],
    "diehard": ["......O.", "OO......", ".O...OOO"],
}


def empty_board(rows, cols):
    return np.zeros((rows, cols), dtype=np.uint8)


def random_board(rows, cols):
    return (np.random.random((rows, cols)) < RANDOM_DENSITY).astype(np.uint8)


def count_neighbors(board):
    """
    Count the live neighbors of every cell, using np.roll to shift the board:
    np.roll(board to shift, offset, 0 for Y or 1 for X).
    Adding up columns of 3 cells and then rows of 3 columns gives each 3x3 block
    with 4 shifts instead of 16.
    """
    columns = board + np.roll(board, 1, axis=0) + np.roll(board, -1, axis=0)
    blocks = columns + np.roll(columns, 1, axis=1) + np.roll(columns, -1, axis=1)
    return blocks - board  # A cell is not its own neighbor.


def next_generation(board):
    neighbors = count_neighbors(board)
    # Convert to boolean so that ~ is a logical negation, not a bitwise one.
    # NumPy processes the whole board at once: True is a live cell, False a dead one.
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


def cell_at(pos, offset):
    """Return the (row, col) under a pixel. It may lie outside the board."""
    return (pos[1] - offset[1]) // CELL_SIZE, (pos[0] - offset[0]) // CELL_SIZE


def on_board(board, cell):
    return 0 <= cell[0] < board.shape[0] and 0 <= cell[1] < board.shape[1]


def draw_line(board, start, end, value):
    """Set every cell from start to end, so that fast drags leave no gaps."""
    steps = max(abs(end[0] - start[0]), abs(end[1] - start[1]), 1)
    for i in range(steps + 1):
        cell = tuple(round(a + (b - a) * i / steps) for a, b in zip(start, end))
        if on_board(board, cell):
            board[cell] = value


def stamp(board, pattern, row, col):
    """Write a pattern with its top-left corner at (row, col), wrapping around the edges."""
    rows, cols = board.shape
    for i, line in enumerate(pattern):
        for j, char in enumerate(line):
            if char == "O":
                board[(row + i) % rows, (col + j) % cols] = 1


def create_window():
    return pygame.Window(title="Game of Life", size=pygame.display.get_desktop_sizes()[0], resizable=True)


def draw_board(screen, board, offset):
    screen.fill(0)  # (0, 0, 0) is black.
    # Surfarray expects an [x, y] array but the board is [y, x], so it is transposed.
    gray = (board.T * 255).astype(int)
    # Build a small surface with 1 px per cell and scale it up,
    # which is faster than drawing the cells one by one.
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
        self.speed = SPEED
        self.brush = None  # Value painted by the current drag, or None if there is no drag.
        self.last_cell = None
        self.generation = 0
        self.elapsed_ms = 0
        self.running = True

    def check_resize(self, screen):
        if screen.get_size() != self.window_size:
            self.window_size = screen.get_size()
            self.rows, self.cols, self.offset = compute_layout(self.window_size)
            self.board = resize_board(self.board, self.rows, self.cols)
            self.brush = None

    def step(self):
        self.board = next_generation(self.board)
        self.generation += 1

    def change_speed(self, change):
        index = SPEEDS.index(self.speed) + change
        self.speed = SPEEDS[max(0, min(index, len(SPEEDS) - 1))]

    def place_pattern(self, index):
        cell = cell_at(pygame.mouse.get_pos(), self.offset)
        if on_board(self.board, cell):
            stamp(self.board, list(PATTERNS.values())[index], *cell)

    def handle_key(self, key):
        if key == pygame.K_SPACE:
            self.paused, self.elapsed_ms, self.brush = not self.paused, 0, None
        elif key == pygame.K_UP:
            self.change_speed(1)
        elif key == pygame.K_DOWN:
            self.change_speed(-1)
        elif not self.paused:
            return  # The remaining keys edit the board, which requires a pause.
        elif key == pygame.K_n:
            self.step()
        elif key == pygame.K_r:
            self.board, self.generation = random_board(self.rows, self.cols), 0
        elif key == pygame.K_e:
            self.board, self.generation = empty_board(self.rows, self.cols), 0
        elif pygame.K_1 <= key < pygame.K_1 + len(PATTERNS):
            self.place_pattern(key - pygame.K_1)

    def start_drawing(self, pos):
        cell = cell_at(pos, self.offset)
        if on_board(self.board, cell):
            # The first cell is toggled, and the drag gives its new value to the others.
            self.brush, self.last_cell = 1 - self.board[cell], cell
            self.board[cell] = self.brush

    def keep_drawing(self, pos):
        cell = cell_at(pos, self.offset)
        draw_line(self.board, self.last_cell, cell, self.brush)
        self.last_cell = cell

    def handle_events(self):
        for event in pygame.event.get():
            if event.type == pygame.QUIT:
                self.running = False
            elif event.type == pygame.KEYDOWN:
                self.handle_key(event.key)
            elif event.type == pygame.MOUSEBUTTONDOWN and event.button == 1 and self.paused:
                self.start_drawing(event.pos)
            elif event.type == pygame.MOUSEMOTION and event.buttons[0] and self.brush is not None:
                self.keep_drawing(event.pos)
            elif event.type == pygame.MOUSEBUTTONUP and event.button == 1:
                self.brush = None

    def update(self, dt):
        if self.paused:
            return

        # If a frame takes too long, compute several generations to keep the pace.
        self.elapsed_ms += min(dt, MAX_FRAME_MS)
        interval = 1000 / self.speed
        while self.elapsed_ms >= interval:
            self.step()
            self.elapsed_ms -= interval

    def update_title(self):
        state = "Paused" if self.paused else "Running"
        title = (f"Game of Life | {state} | Generation {self.generation} | "
                 f"Live cells {self.board.sum()} | {self.speed} gen/s")
        if title != self.window.title:
            self.window.title = title

    def draw(self, screen):
        draw_board(screen, self.board, self.offset)
        self.update_title()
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
