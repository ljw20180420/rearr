/**
 * @file utils.hpp
 * @author Jingwei Li (ljw2017@sjtu.edu.cn)
 * @brief Auxilary utils.
 * @date 2024-12-24
 *
 * @copyright Copyright (c) 2024
 *
 */

#pragma once

#include <bits/stdc++.h>

void write_time(std::string_view name, float time)
{
    ssize_t bytes_written = write(4, name.data(), name.size());
    if (bytes_written == -1)
    {
        // std::cerr << "cannot write time\n";
        return;
    }
    char buffer[64];
    auto [ptr, ec] = std::to_chars(buffer, buffer + sizeof(buffer), time);
    if (ec == std::errc())
    {
        *ptr = '\n';
        ++ptr;
        size_t length = ptr - buffer;
        ssize_t bytes_written = write(4, buffer, length);
    }
}

std::tuple<std::deque<std::deque<std::string>>, std::deque<std::deque<size_t>>, std::deque<std::deque<size_t>>, size_t> read_reference()
{
    std::deque<std::deque<std::string>> refss;
    std::deque<std::deque<size_t>> upper_boundariess, down_boundariess;
    size_t max_ref_sz = 0;
    std::unique_ptr<FILE, decltype(&std::fclose)> ref_fd(fdopen(3, "r"), &std::fclose);
    if (!ref_fd)
    {
        std::perror("failed to to file descriptor 3 for read references");
        std::exit(EXIT_FAILURE);
    }
    char buffer_ref[128];
    std::stringstream line;
    bool end_of_file = false;
    do
    {
        bool full_line = false;
        if (fgets(buffer_ref, sizeof(buffer_ref), ref_fd.get()))
        {
            /// @brief strcspn cut at \0 by default, so \n is enough
            size_t content_size = strcspn(buffer_ref, "\n");
            if (content_size < strlen(buffer_ref))
            {
                /// @brief encounter \n
                buffer_ref[content_size] = '\0';
                full_line = true;
            }
            line << buffer_ref;
        }
        else
        {
            end_of_file = true;
            if (line.str().size())
            {
                /// @brief handle the edge case that buffer end aligns the file end
                full_line = true;
            }
        }
        if (!full_line)
        {
            continue;
        }

        refss.emplace_back();
        upper_boundariess.emplace_back();
        down_boundariess.emplace_back();
        size_t ub, db;
        std::string ref;
        while (line >> ub >> ref >> db)
        {
            upper_boundariess.back().push_back(ub);
            refss.back().push_back(ref);
            down_boundariess.back().push_back(db);
            std::transform(refss.back().back().begin(), refss.back().back().end(), refss.back().back().begin(), toupper);
            max_ref_sz = refss.back().back().size() > max_ref_sz ? refss.back().back().size() : max_ref_sz;
        }
        line.clear();
        line.str("");
    } while (!end_of_file);

    /// @brief Handle exception that no reference is provided.
    if (!max_ref_sz)
    {
        std::cerr << "empty reference loaded\n";
        std::exit(EXIT_FAILURE);
    }

    return std::make_tuple(refss, upper_boundariess, down_boundariess, max_ref_sz);
}
