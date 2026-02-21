aa_groups = {'hydrophobic': set('AVILMFYW'), #множество для быстроты обработки за счёт хэш функции 
    'hydrophilic_neu': set('STNQ'),
    'hydrophilic_pos': set('KRH'),
    'hydrophilic_neg': set('DE')}

import time
from Bio import SeqIO 

class AnalyzerP:
    def __init__(self):
        self.results = {} #будет хранить статистику по всем проанл. белкам
        for x in aa_groups.keys(): #мы берём каждое название из словаре кладём в другой и потом добавляем всем значение ноль
            self.results[x] = 0
        self.results['other'] = 0    

    def analyze_sequence(self, sequence):
        loc_counts = {}
        for x in aa_groups.keys():
            loc_counts[x] = 0
        loc_counts['other'] = 0
        for aa in sequence.upper():
            found = False
            for x, y in aa_groups.items(): #айтемс для того чтобы взять и название и набор букв
                if aa in y:
                    loc_counts[x] += 1
                    found = True
                    break
            if not found:
                loc_counts['other'] += 1
        return loc_counts    

import threading
import queue
from queue import Empty

def thread(tqueue, b_results, lock, analyzer):
    while True:
        try: #берём ожидание 1 секунду чтобы поток после выполнения задачи не ждал бесконечно и выдал исключение
            seq_record = tqueue.get(timeout = 1) #берём задачу из очереди
        except Empty:
            break
        seq_str = str(seq_record.seq)    
        loc_res = analyzer.analyze_sequence(seq_str)
        with lock:
            for x, y in loc_res.items():
                b_results[x] += y
        tqueue.task_done() #метод кью чтобы очередь поняла что на каждую задачу пришло подверждение выполнения

def run_threading(fasta_file, num_threads = 13): #из-за gil потоки не смогут работать на разных ядрах одновременно поэтому разницы в количестве потоков почти не будет
    tqueue = queue.Queue()
    b_results = {group: 0 for group in aa_groups.keys()}
    b_results['other'] = 0
    lock = threading.Lock() #функция трединга
    analyzer = AnalyzerP()
    sequences = list(SeqIO.parse(fasta_file, 'fasta')) #генератор который читает всё по одному бедку за раз. +берём в лист чтобы разложить белки по очереди + пишем фаста для библиотеки биопитон чтобы она ориентировалась как выглядят последовательности внутри неё
    for seq in sequences:
        tqueue.put(seq)
    threads = []
    start_time = time.time()
    for x in range(num_threads):
        t = threading.Thread(target = thread, args = (tqueue, b_results, lock, analyzer))
        t.start()
        threads.append(t)
    for x in threads:
        x.join() #главная программа ждёт завершения работы каждого потока чтобы посчитать время. т.е. тут пауза всей всей программы
    duration = time.time() - start_time    
    print(f'time: {duration} seconds')
    return duration

import multiprocessing
def process(tqueue, common_dict, lock, analyzer): #нам нужны аргументы лок и словарь общий для передачи перменных между процессов
    while True:
        try:
            seq_str = tqueue.get_nowait() #сам метод гет блокирующий после чего ос переходит в спящий режим и отдаёт ресурсы другим  программам а гет ноувейт без получения данных мгновенно выводит исключение при отсут данных в очереди
        except Empty:
            break    
        loc_res = analyzer.analyze_sequence(seq_str)
        with lock: #т.к. в многопроцес программировании есть понятие изолированного адресного пространства то каждый процесс имеет собственную оп 
            for x, y in loc_res.items():
                current = common_dict.get(x, 0) #тут ноль вписываем во все ключи
                common_dict[x] = current + y #делаем подробно чтобы разделить процессы и они не делали одну работу вдвоём
                '''общий словарь связывается с объектом в памяти управляющего процесса
                любая операция с ним это передача сообщения по каналам межпроцессного взаимодействия (IPC)'''
                '''в потоках всё по очереди а тут мы параллельно но записываем по очереди '''
def run_processing(fasta_file, num_proc = 13):
    manager = multiprocessing.Manager() #управление общим словарём и очередью
    tqueue = manager.Queue()
    common_dict = manager.dict()
    analyzer = AnalyzerP()
    lock = manager.Lock() #все эти функции могут видеть процессы сообща
    for sequence in SeqIO.parse(fasta_file, 'fasta'):
        tqueue.put(str(sequence.seq))
    processes = []
    start_time = time.time()
    for x in range(num_proc):
        p = multiprocessing.Process(target = process, args = (tqueue, common_dict, lock, analyzer)) #создает новую копию программы 
        p.start()#oc выделяет процессу отдельное ядро процессора и запускает его
        processes.append(p)
    for x in processes:
        x.join() 
    duration = time.time() - start_time
    final = dict(common_dict)  
    print(f'time:{duration} seconds')
    return duration

import matplotlib.pyplot as plt

def prep_t_files(fasta_file, sizes):
    test_files = []
    all_records = list(SeqIO.parse(fasta_file, "fasta"))
    for x in sizes:
        fname = f'test_{x}.fasta'
        SeqIO.write(all_records[:x], fname, "fasta")
        test_files.append(fname)
    return test_files

def gra1(test_files, sizes): #График времени от колва данныз при фиксированном количестве исполнителей
    t_times = []
    p_times = []
    for x in test_files:
        t_times.append(run_threading(x, num_threads = 6))
        p_times.append(run_processing(x, num_proc = 6))
    plt.figure(figsize = (10, 6))
    plt.plot(sizes, t_times, marker = 'o', color = 'green', label = 'threading')
    plt.plot(sizes, p_times, marker = 's', color = 'red', label = 'multiprocessing')
    plt.xlabel('amount of data')
    plt.ylabel('time in sec')
    plt.title('dependence of time on the amount of data')
    plt.legend()
    plt.grid(True)
    plt.savefig('time_vs_data_size.png')
    plt.show()

def gra2(fasta_file):#график времени от количества исполнителей на всём файле
    counts = [1, 2, 4, 8, 10, 12]
    t_times = []
    p_times = []
    for x in counts:
        t_times.append(run_threading(fasta_file, num_threads = x))
        p_times.append(run_processing(fasta_file, num_proc = x))
    plt.figure(figsize = (10, 6))
    plt.plot(counts, t_times, marker = 'o', color = 'green', label = 'threading')
    plt.plot(counts, p_times, marker = 's', color = 'red', label = 'multiprocessing')
    plt.xlabel('amount of threads or processes')
    plt.ylabel('time in sec')
    plt.title('dependence of time on the amount of threads or processes')
    plt.legend()
    plt.grid(True)
    plt.savefig('time_vs_workers.png')
    plt.show()

if __name__ == '__main__': #чтобы не было рекурсивного импорта (запуска множества процессов)
    fasta_file = r'C:\Users\veram\.conda\OneDrive\Documents\labs\lab 21\uniprotkb_insulin_2026_02_17.fasta'
    sizes = [100, 1000, 10000]
    small_files = prep_t_files(fasta_file, sizes)
    print('test 1 with 1 thread and small file')
    duration = run_threading(small_files[0], num_threads = 1)
    print(f'time: {duration}')
    print('test 2 with dependence of time on the amount of data and fixed workers')
    gra1(small_files, sizes)
    print('dependence of time on the amount of threads or processes with the fixed file')
    gra2(fasta_file)
    '''гарантирует что код внутри него (запуск процессов, чтение файла) выполнит только основной файл
      а копии процессы просто подгрузят функции и классы не запуская ничего лишнего'''