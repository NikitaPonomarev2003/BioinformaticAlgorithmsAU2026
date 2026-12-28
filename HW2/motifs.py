

from collections import Counter


def score(motifs: list[str]) -> int:
    """
    Строит консенсусную строку по набору мотивов и возвращает суммарное
    количество символов, не совпадающих с ней.
    Чем меньше значение, тем лучше (однороднее) набор мотивов.
    """
    # Пустой набор мотивов — несовпадений нет
    if not motifs:
        return 0

    t = len(motifs)        # число мотивов (строк)
    k = len(motifs[0])     # длина каждого мотива (число столбцов)
    total_mismatches = 0   # накопитель суммарных несовпадений

    # Проходим по каждому столбцу (позиции) мотивов
    for j in range(k):
        # Считаем частоту каждого символа в столбце j:
        # например, для столбца "AAT" получим Counter({'A': 2, 'T': 1})
        counts = Counter(motif[j] for motif in motifs)

        # Частота самого популярного символа — это "голоса" за консенсус
        # (именно этот символ попадёт в консенсусную строку в позицию j)
        max_freq = max(counts.values())

        # Все остальные символы в столбце — несовпадения с консенсусом:
        # t - max_freq = сколько символов НЕ равны консенсусному
        total_mismatches += t - max_freq

    # Итоговое число несовпадений по всем столбцам
    return total_mismatches


def profile_with_pseudocounts(motifs: list[str]) -> dict[str, list[float]]:
    t = len(motifs)      # сколько всего строк (мотивов)
    k = len(motifs[0])   # длина каждого мотива (количество столбцов)
    
    # Заготовка пустого ответа: для каждой буквы свой будущий список вероятностей
    profile = {
        "A": [],
        "C": [],
        "G": [],
        "T": [],
    }
    
    # Идём по каждому столбцу слева направо (от 0 до k-1)
    for j in range(k):
        # 1. Собираем все буквы j-го столбца в одну обычную строку
        column = ""
        for motif in motifs:
            column += motif[j]
            
        # 2. Считаем каждую букву, прибавляем 1 и делим на (t + 4)
        for nuc in ["A", "C", "G", "T"]:
            count = column.count(nuc)        # сколько раз буква реально встретилась
            prob = (count + 1) / (t + 4)     # формула с pseudocount +1
            profile[nuc].append(prob)        # добавляем число в нужную строку таблицы
            
    return profile

def profile_probability(
    pattern: str,
    profile: dict[str, list[float]],
) -> float:
    """Return Pr(pattern | profile)."""
    # Начинаем с 1.0, так как дальше будем перемножать вероятности всех букв
    prob = 1.0

    # Проходим по всем буквам k-мера: j — индекс позиции (0, 1, 2...), nuc — сама буква
    for j in range(len(pattern)):
        nuc = pattern[j]
        # Берем вероятность буквы nuc на позиции j из профиля и умножаем на накопленный результат
        prob *= profile[nuc][j]

    # Возвращаем итоговую вероятность всего k-мера
    return prob

def profile_most_probable_kmer(
    text: str,
    k: int,
    profile: dict[str, list[float]],
) -> str:
    """Return the first profile-most probable k-mer in text."""
    # Берем самый первый k-мер из текста как стартовый «лучший» вариант
    best_kmer = text[:k]
    best_prob = 0

    # Двигаем окно длины k по всей строке text от начала до конца
    for i in range(len(text) - k + 1):
        # Вырезаем текущий кусок (k-мер) начиная с позиции i
        kmer = text[i : i + k]
        # Считаем вероятность этого k-мера по профильной матрице
        prob = profile_probability(kmer, profile)
        # Если вероятность строго больше найденного ранее максимума (при равенстве оставляем первый)
        if prob > best_prob:
            # Запоминаем новую максимальную вероятность и сам k-мер
            best_prob = prob
            best_kmer = kmer

    # Возвращаем самый вероятный k-мер
    return best_kmer

def greedy_motif_search(
    dna: list[str],
    k: int,
) -> list[str]:
    """Return motifs found by greedy search with pseudocounts."""
    t = len(dna)  # Сколько всего строк ДНК в наборе

    # Стартовый «лучший» набор: просто первые k-меры из каждой строки
    best_motifs = [seq[:k] for seq in dna]
    best_score = score(best_motifs)

    # Внешний цикл: перебираем ВСЕ возможные k-меры в первой строке dna[0]
    first_seq = dna[0]
    for i in range(len(first_seq) - k + 1):
        # Начинаем собирать новый набор мотивов с текущего k-мера первой строки
        motifs = [first_seq[i : i + k]]

        # Внутренний цикл: идём по всем остальным строкам ДНК (от 1 до t-1)
        for j in range(1, t):
            # Строим профиль по тем мотивам, которые уже успели собрать
            profile = profile_with_pseudocounts(motifs)
            # Ищем в j-й строке ДНК самый вероятный k-мер под этот профиль
            next_motif = profile_most_probable_kmer(dna[j], k, profile)
            # Добавляем найденный k-мер в наш текущий набор
            motifs.append(next_motif)

        # Когда собрали по 1 k-меру из всех t строк, оцениваем качество набора
        current_score = score(motifs)
        # Строгое неравенство '<': при равном Score оставляем ранее найденный набор
        if current_score < best_score:
            best_score = current_score
            best_motifs = motifs

    return best_motifs

# Вставьте скопированный датасет со страницы BA2C между тройными кавычками:
raw_data = """
ACCTGTTTATTGCCTAAGTTCCGAACAAACCCAATATAGCCCGAGGGCCT
5
0.2 0.2 0.3 0.2 0.3
0.4 0.3 0.1 0.5 0.1
0.3 0.3 0.5 0.2 0.4
0.1 0.2 0.1 0.1 0.2
"""

lines = [line.strip() for line in raw_data.strip().splitlines() if line.strip()]

text = lines[0]
k_ba2c = int(lines[1])
profile = {
    nuc: [float(x) for x in lines[2 + i].split()]
    for i, nuc in enumerate(("A", "C", "G", "T"))
}

print("Тест BA2C:", profile_most_probable_kmer(text, k_ba2c, profile))


if __name__ == "__main__":
    # Проверка на тестовом примере из условия BA2E
    sample_dna = [
        "GGCGTTCAGGCA",
        "AAGAATCAGTCA",
        "CAAGGAGTTCGC",
        "CACGTCAATCAC",
        "CAATAATATTCG",
    ]
    res = greedy_motif_search(sample_dna, 3)
    print("Тест BA2E:", *res)
    print("Score:", score(res))